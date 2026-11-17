// Pipeline from Nirvana output to PriVA's rules. Every step is a
// Nextflow task; --action picks the step to run. See README.md.

include { MANE_SELECT_LIST } from './modules/nirvana_reader'
include { NIRVANA_READER } from './modules/nirvana_reader'
include { FETCH_ENSEMBL_CORE_TABLES } from './modules/domain_spans'
include { BUILD_DOMAIN_SPANS } from './modules/domain_spans'
include { EXPORT_PRIVA_INTOLERANT_LIST } from './modules/domain_lookup'
include { JUDGE_DOMAIN_FUNCTION } from './modules/domain_lookup'
include { DOMAIN_LOOKUP } from './modules/domain_lookup'
include { EXPRESSION_LOOKUP } from './modules/expression_lookup'
include { JOIN_CONCEPTS } from './modules/join_concepts'
include { EXPORT_PRIVA_CLINVAR_CACHES } from './modules/acmg_criteria'
include { BUILD_GENE_GATE } from './modules/acmg_criteria'
include { ACMG_CRITERIA } from './modules/acmg_criteria'
include { BUILD_EFFECT_CACHE } from './modules/history_matcher'
include { BUILD_LARGE_CLINVAR_VCF } from './modules/history_matcher'
include { BUILD_PROJECTED_EFFECT_CACHE } from './modules/history_matcher'
include { MATCH_EFFECT } from './modules/history_matcher'
include { BUILD_ALLELE_CACHE } from './modules/history_matcher'
include { MATCH_ALLELE } from './modules/history_matcher'
include { RECORDS_TO_ANNOTSV_VCF } from './modules/annotsv'
include { RUN_ANNOTSV } from './modules/annotsv'
include { COLLECT_ANNOTSV } from './modules/annotsv'

def need(name) {
    if( !params[name] ) {
        error "--${name} is required for --action ${params.action}"
    }
    return params[name]
}

workflow {
    need('outdir')
    if( params.action == 'nirvana_reader' ) {
        jsons = channel
            .fromPath(need('nirvana_json'), checkIfExists: true)
            .map { f -> tuple(f.name.replaceAll(/\.json(\.gz)?$/, ''), f) }
        // Nirvana marks MANE Select on RefSeq entries only; the
        // Ensembl list comes from a file or from the annotation.
        mane_ids = []
        if( params.mane_select_ids ) {
            mane_ids = file(params.mane_select_ids, checkIfExists: true)
        }
        else if( params.annotation ) {
            mane_ids = MANE_SELECT_LIST(
                file(params.annotation, checkIfExists: true))
        }
        NIRVANA_READER(jsons, mane_ids, params.transcript_set,
            params.biotypes, params.outside_consequences,
            params.annotator_prefix)
    }
    else if( params.action == 'build_domain_spans' ) {
        tables = FETCH_ENSEMBL_CORE_TABLES(params.ensembl_core_url)
        BUILD_DOMAIN_SPANS(tables, params.ensembl_release,
            params.drop_sources)
    }
    else if( params.action == 'export_intolerant_list' ) {
        EXPORT_PRIVA_INTOLERANT_LIST(
            file(need('intolerant_pickle'), checkIfExists: true))
    }
    else if( params.action == 'judge_domain_function' ) {
        JUDGE_DOMAIN_FUNCTION(
            file(need('domain_spans'), checkIfExists: true),
            file(need('priva_interpro_dir'), checkIfExists: true))
    }
    else if( params.action == 'domain_lookup' ) {
        DOMAIN_LOOKUP(
            channel.fromPath(need('nmd_table'), checkIfExists: true),
            file(need('domain_spans'), checkIfExists: true),
            file(need('intolerant_list'), checkIfExists: true),
            file(need('domain_judgement'), checkIfExists: true))
    }
    else if( params.action == 'expression_lookup' ) {
        tissues = params.pext_tissues
            ? files(params.pext_tissues, checkIfExists: true)
            : []
        EXPRESSION_LOOKUP(
            channel.fromPath(need('nmd_table'), checkIfExists: true),
            file(need('annotation'), checkIfExists: true),
            file(need('pext_mean'), checkIfExists: true),
            tissues)
    }
    else if( params.action == 'join_concepts' ) {
        JOIN_CONCEPTS(
            file(need('nmd_table'), checkIfExists: true),
            file(need('nirvana_rows'), checkIfExists: true),
            file(need('domain_lookup_table'), checkIfExists: true),
            file(need('expression_lookup_table'), checkIfExists: true))
    }
    else if( params.action == 'export_clinvar_caches' ) {
        EXPORT_PRIVA_CLINVAR_CACHES(
            file(need('clinvar_exon_af_pickle'), checkIfExists: true),
            file(need('clinvar_aa_pickle'), checkIfExists: true),
            file(need('clinvar_splice_pickle'), checkIfExists: true))
    }
    else if( params.action == 'build_gene_gate' ) {
        BUILD_GENE_GATE(
            file(need('annotation'), checkIfExists: true),
            file(need('clinvar_transcripts'), checkIfExists: true),
            file(need('priva_data_dir'), checkIfExists: true))
    }
    else if( params.action == 'acmg_criteria' ) {
        ACMG_CRITERIA(
            file(need('concepts'), checkIfExists: true),
            file(need('gene_gate'), checkIfExists: true),
            file(need('exon_af'), checkIfExists: true),
            file(need('repeats'), checkIfExists: true),
            params.annotsv_table
                ? file(params.annotsv_table, checkIfExists: true) : [])
    }
    else if( params.action == 'build_effect_cache' ) {
        keep = params.history_transcripts
            ? file(params.history_transcripts, checkIfExists: true)
            : []
        BUILD_EFFECT_CACHE(
            files(need('clinvar_vep_vcfs'), checkIfExists: true),
            keep, need('history_release'), params.history_groups)
    }
    else if( params.action == 'build_large_clinvar_vcf' ) {
        BUILD_LARGE_CLINVAR_VCF(
            file(need('clinvar_summary'), checkIfExists: true),
            file(need('clinvar_vcf'), checkIfExists: true),
            file(need('reference_fasta'), checkIfExists: true),
            file(need('reference_fasta') + '.fai', checkIfExists: true),
            need('history_release'))
    }
    else if( params.action == 'build_projected_effect_cache' ) {
        keep = params.history_transcripts
            ? file(params.history_transcripts, checkIfExists: true)
            : []
        BUILD_PROJECTED_EFFECT_CACHE(
            files(need('projected_tables'), checkIfExists: true),
            file(need('allele_cache'), checkIfExists: true),
            keep, need('history_release'), params.history_groups)
    }
    else if( params.action == 'match_effect' ) {
        MATCH_EFFECT(
            channel.fromPath(need('concepts'), checkIfExists: true),
            files(need('effect_cache'), checkIfExists: true))
    }
    else if( params.action == 'build_allele_cache' ) {
        if( params.dgap_gvf as boolean != params.clinvar_submissions as boolean ) {
            error "--dgap_gvf and --clinvar_submissions go together"
        }
        BUILD_ALLELE_CACHE(
            file(need('clinvar_summary'), checkIfExists: true),
            params.dgap_gvf ? file(params.dgap_gvf, checkIfExists: true) : [],
            params.clinvar_submissions
                ? file(params.clinvar_submissions, checkIfExists: true) : [],
            need('history_release'), params.dgap_release)
    }
    else if( params.action == 'match_allele' ) {
        records = channel
            .fromPath(need('nirvana_records'), checkIfExists: true)
            .map { f -> tuple(
                f.name.replaceAll(/(_Nirvana_Records)?\.tsv(\.gz)?$/, ''), f) }
        MATCH_ALLELE(records,
            file(need('allele_cache'), checkIfExists: true))
    }
    else if( params.action == 'annotsv' ) {
        records = channel
            .fromPath(need('nirvana_records'), checkIfExists: true)
            .map { f -> tuple(
                f.name.replaceAll(/(_Nirvana_Records)?\.tsv(\.gz)?$/, ''), f) }
        vcf = RECORDS_TO_ANNOTSV_VCF(records, params.annotsv_min_size).vcf
        // a val input cannot be null: '' means <annotsv_env>/share/AnnotSV
        table = RUN_ANNOTSV(vcf, need('annotsv_env'),
            params.annotsv_annotations ?: '', params.annotsv_tx,
            params.annotsv_min_size).table
        COLLECT_ANNOTSV(table)
    }
    else {
        error "Unknown --action '${params.action}'. Use " +
            "nirvana_reader, build_domain_spans, export_intolerant_list, " +
            "judge_domain_function, domain_lookup, expression_lookup, " +
            "join_concepts, export_clinvar_caches, build_gene_gate, " +
            "acmg_criteria, build_effect_cache, build_large_clinvar_vcf, " +
            "build_projected_effect_cache, match_effect, " +
            "build_allele_cache, match_allele or annotsv."
    }
}
