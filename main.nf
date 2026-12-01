// Pipeline from Nirvana output to PriVA's rules. Every step is a
// Nextflow task; --action picks the step to run. See README.md.

include { MANE_SELECT_LIST } from './modules/nirvana_reader'
include { NIRVANA_READER } from './modules/nirvana_reader'
include { NIRVANA_INDEX } from './modules/nirvana_reader'
include { NMD_PROJECTOR } from './modules/sv_annotation'
include { VEP_PROTEIN_CHANGE } from './modules/sv_annotation'
include { PRIVA_CACHE_ANNOTATION } from './modules/sv_annotation'
include { CLINVAR_CRITERIA } from './modules/sv_annotation'
include { COHORT_CONTROLS } from './modules/sv_annotation'
include { PP1_SEGREGATION } from './modules/sv_annotation'
include { SV_PHASE } from './modules/sv_annotation'
include { SV_RANK } from './modules/sv_annotation'
include { FETCH_ENSEMBL_CORE_TABLES } from './modules/domain_spans'
include { BUILD_DOMAIN_SPANS } from './modules/domain_spans'
include { EXPORT_PRIVA_INTOLERANT_LIST } from './modules/domain_lookup'
include { EXPORT_PRIVA_PM1_REGIONS } from './modules/domain_lookup'
include { JUDGE_DOMAIN_FUNCTION } from './modules/domain_lookup'
include { DOMAIN_LOOKUP } from './modules/domain_lookup'
include { EXPRESSION_LOOKUP } from './modules/expression_lookup'
include { JOIN_CONCEPTS } from './modules/join_concepts'
include { EXPORT_PRIVA_CLINVAR_CACHES } from './modules/acmg_criteria'
include { BUILD_GENE_GATE } from './modules/acmg_criteria'
include { ACMG_CRITERIA } from './modules/acmg_criteria'
include { CADD_SV_INPUT } from './modules/cadd_sv'
include { CADD_SV } from './modules/cadd_sv'
include { BUILD_EFFECT_CACHE } from './modules/history_matcher'
include { BUILD_LARGE_CLINVAR_VCF } from './modules/history_matcher'
include { BUILD_PROJECTED_EFFECT_CACHE } from './modules/history_matcher'
include { BUILD_PROTEIN_CHANGE_CACHE } from './modules/history_matcher'
include { MATCH_EFFECT } from './modules/history_matcher'
include { BUILD_ALLELE_CACHE } from './modules/history_matcher'
include { MATCH_ALLELE } from './modules/history_matcher'
include { BUILD_GNOMAD_SV_USER_FILES } from './modules/annotsv'
include { RECORDS_TO_ANNOTSV_VCF } from './modules/annotsv'
include { RUN_ANNOTSV } from './modules/annotsv'
include { COLLECT_ANNOTSV } from './modules/annotsv'
include { CHECK_SAMPLES } from './modules/cohort_steps'
include { CODING_FILTER } from './modules/cohort_steps'
include { CODING_FILTER_NIRVANA } from './modules/cohort_steps'
include { PEDIGREE_FILTER } from './modules/cohort_steps'
include { SITES_VCF as STIX_SITES } from './modules/cohort_steps'
include { SITES_VCF as ANNOTSV_SITES } from './modules/cohort_steps'
include { POPULATION_FILTER } from './modules/cohort_steps'
include { FREQUENCY_FILTER } from './modules/cohort_steps'
include { SV_CLASSIFY } from './modules/cohort_steps'
include { SV_CLASSIFY as SV_CLASSIFY_BEFORE_PHASE } from './modules/cohort_steps'
include { CNV_CLASSIFY } from './modules/cohort_steps'
include { TR_CLASSIFY } from './modules/cohort_steps'
include { WORKFLOW_REPORT } from './modules/cohort_steps'
include { KEEP_ROWS } from './modules/cohort_steps'
include { CNV_CONCAT } from './modules/cohort_inputs'
include { STRCHIVE_TABLE } from './modules/cohort_inputs'
include { MECHANISM_HUB } from './modules/cohort_inputs'
include { STIX_ANNOTATE } from './modules/stix'
include { STIX_EXCORD } from './modules/stix'
include { STIX_GIGGLE_INDEX } from './modules/stix'
include { STIX_SAMPLE_DATABASE } from './modules/stix'
include { STIX_TRUTH_SUBSET } from './modules/stix'
include { STIX_TRUTH_CHECK } from './modules/stix'
include { STIX_ANNOTATE as STIX_ANNOTATE_TRUTH } from './modules/stix'
include { STIX_SETS } from './modules/stix_sets'
include { stixSetRows } from './modules/stix_sets'

def need(name) {
    if( !params[name] ) {
        error "--${name} is required for --action ${params.action}"
    }
    return params[name]
}

// A cache the annotation tasks reuse: its own parameter when given, else
// the file of that name in the bundle folder (--cache_bundle; README).
def cache(name, in_bundle) {
    if( params[name] ) {
        return params[name]
    }
    if( !params.cache_bundle ) {
        error "--${name} or --cache_bundle is required for --action ${params.action}"
    }
    return "${params.cache_bundle}/${in_bundle}"
}

// PriVA's gene-condition hub (privasv mechanism-hub) over the criteria
// tables: each SV x transcript row's effect and the inheritance and
// penetrance the class and ranking steps read. PriVA's own four files, each
// its own parameter or the bundle's copy of PriVA's data/ file. A named
// workflow, because Nextflow calls a task only from a workflow.
workflow MECHANISM_HUB_TABLE {
    take:
    criteria

    main:
    hub = MECHANISM_HUB(criteria,
        file(cache('gene_inheritance_cache', 'hpo_condition_mechanism_cache.json.gz'), checkIfExists: true),
        file(cache('hgnc_table', 'hgnc_non_alt_loci_set_sha256_890b18743cc8.tsv'), checkIfExists: true),
        file(cache('clingen_dosage', 'gene_dosage_sensitivity.hg19.tsv'), checkIfExists: true),
        file(cache('loeuf_table', 'loeuf_dataset.tsv.gz'), checkIfExists: true))

    emit:
    table = hub.table
    counts = hub.counts
}

// PriVA's PM1 regions for the criteria task: --pm1_regions, or the
// bundle's table when it is there; without either PM1 uses the functional
// domains only.
def pm1Regions() {
    if( params.pm1_regions ) {
        return file(params.pm1_regions, checkIfExists: true)
    }
    if( params.cache_bundle ) {
        def f = file("${params.cache_bundle}/PriVA_PM1_Regions.tsv.gz")
        if( f.exists() ) {
            return f
        }
    }
    return []
}

// For PS1 and PM5 (29 November 2026): the confident pathogenic ClinVar
// protein changes (--known_changes: PriVA's PM5 index of small variants is
// enough; the large ClinVar records' file of build_protein_change_cache may
// be added, optional, a side track). Without --known_changes PS1
// and PM5 are not assessed ('.'). PriVA's allele-level gain-of-function list
// is not used for SV records (removed 29 November 2026; the user: "GOF here is
// only for GENE level inheritance and penetrance mode determination bundled
// with LOF").
def knownChanges() {
    if( !params.known_changes ) {
        return []
    }
    params.known_changes.toString().tokenize(',')
        .collect { p -> files(p.trim(), checkIfExists: true) }.flatten()
}

// The evidence files of a STIX index: STIX opens them at query time by
// the relative path the index recorded (beds/<Sample>.bed.gz).
def stixBeds() {
    def d = params.stix_beds ?: "${file(need('stix_index')).parent}/beds"
    return file(d, type: 'dir', checkIfExists: true)
}

workflow {
    if( params.max_stix_share != null ) {
        error "--max_stix_share is now --max_stix_frequency (with " +
            "--stix_frequency_unit people it is the share of people, as before)"
    }
    need('outdir')
    if( params.action == 'nirvana_reader' ) {
        jsons = channel
            .fromPath(need('nirvana_json'), checkIfExists: true)
            .map { f -> tuple(f.name.replaceAll(/\.json(\.gz)?$/, ''), f) }
        // Nirvana marks MANE Select on RefSeq entries only; the
        // Ensembl list comes from a file or from the annotation.
        mane_ids = []
        coding_ids = []
        if( params.mane_select_ids ) {
            mane_ids = file(params.mane_select_ids, checkIfExists: true)
        }
        else if( params.annotation ) {
            lists = MANE_SELECT_LIST(
                file(params.annotation, checkIfExists: true))
            mane_ids = lists.ids
            coding_ids = lists.protein_coding
        }
        NIRVANA_READER(jsons, mane_ids, coding_ids, params.transcript_set,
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
            file(need('intolerant_cache'), checkIfExists: true))
    }
    else if( params.action == 'export_pm1_regions' ) {
        EXPORT_PRIVA_PM1_REGIONS(
            file(need('pm1_cache'), checkIfExists: true))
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
            file(need('expression_lookup_table'), checkIfExists: true),
            params.annotsv_table
                ? file(params.annotsv_table, checkIfExists: true) : [],
            params.protein_change_table
                ? file(params.protein_change_table, checkIfExists: true) : [])
    }
    else if( params.action == 'export_clinvar_caches' ) {
        EXPORT_PRIVA_CLINVAR_CACHES(
            file(need('clinvar_exon_af_cache'), checkIfExists: true),
            file(need('clinvar_aa_cache'), checkIfExists: true),
            file(need('clinvar_splice_cache'), checkIfExists: true))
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
                ? file(params.annotsv_table, checkIfExists: true) : [],
            knownChanges(),
            params.cadd_sv_records
                ? file(params.cadd_sv_records, checkIfExists: true) : [],
            params.cadd_sv_scores
                ? file(params.cadd_sv_scores, checkIfExists: true) : [])
    }
    else if( params.action == 'build_protein_change_cache' ) {
        def vfasta = file(need('vep_fasta'), checkIfExists: true)
        BUILD_PROTEIN_CHANGE_CACHE(
            file(need('large_clinvar_vcf'), checkIfExists: true),
            file(need('clinvar_summary'), checkIfExists: true),
            params.history_transcripts
                ? file(params.history_transcripts, checkIfExists: true) : [],
            need('history_release'), vfasta,
            file("${vfasta}.fai", checkIfExists: true),
            need('vep_env'), need('vep_cache'), need('vep_plugins'))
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
        users = params.annotsv_user_files
            ? file(params.annotsv_user_files, checkIfExists: true) : []
        table = RUN_ANNOTSV(vcf, need('annotsv_env'),
            params.annotsv_annotations ?: '', params.annotsv_tx,
            params.annotsv_min_size, users,
            Math.round(params.same_allele_min_overlap * 100)).table
        COLLECT_ANNOTSV(table.join(records), params.annotsv_min_size,
            params.same_allele_min_overlap,
            params.same_allele_min_size_similarity,
            params.same_allele_insertion_distance, params.gnomad_sv_prefix)
    }
    else if( params.action == 'build_gnomad_sv_files' ) {
        BUILD_GNOMAD_SV_USER_FILES(
            file(need('gnomad_sv_bed'), checkIfExists: true),
            file(need('gnomad_sv_header'), checkIfExists: true),
            params.same_allele_insertion_distance, params.gnomad_sv_prefix)
    }
    else if( params.action == 'sv_workflow' ) {
        // SV records, in this order (user, 23 November 2026):
        //  1 sample check against the pedigree
        //  2 index of the Nirvana JSON (records are then read by jumping)
        //  3 Filter A: the reader takes the transcript entries from the
        //    JSON, the filter decides the protein-coding overlap
        //  4 Filter B: the pedigree filter, on the cohort VCF
        //  5 AnnotSV, ending in the map from record ID to its population
        //    frequency annotations
        //  6 population filter: the reader takes Nirvana's population
        //    values from the JSON for the kept records; with AnnotSV's
        //    map, any value supporting a frequency above the limit drops
        //  7 STIX on the kept records, with every sample set of
        //    --stix_sets (long reads, and short reads of other people)
        //  8 STIX filter: the people with evidence against the people
        //    assessed, pooled over the sets, by the same binomial test
        //  9 nmd_projector on the kept records
        // 10 the annotations looked up in the PriVA cache bundle (domains,
        //    expression, PVS1/PM4/BP3 criteria)
        // 11 class by PriVA's rules
        // and, since 24 November: before the class, the ClinVar criteria
        // from the JSON; after it, PriVA's ranking per family and the
        // candidates.
        // Second set of 24 November: the cohort's unaffected people as
        // controls (BS2 and the ranking), PM1 in the criteria task, PP1
        // when --pp1_vcf and --pp1_ped are given, and BP2 and PM3 from
        // the phase task; the class task runs before and after the phase
        vcfs = channel.fromPath(need('sv_vcf'), checkIfExists: true)
            .map { x -> tuple(x.name.replaceAll(/\.vcf(\.gz)?$/, ''), x) }
        ped = file(need('ped'), checkIfExists: true)
        hist = params.history_ids
            ? file(params.history_ids, checkIfExists: true) : []
        gtf = file(need('annotation'), checkIfExists: true)
        check = CHECK_SAMPLES(vcfs, ped).report
        if( params.filter_a_source == 'nirvana' ) {
            // each VCF needs Nirvana's JSON of the same name
            // (<stem>.json.gz), block-compressed as Nirvana writes it
            jsons = channel
                .fromPath(need('nirvana_json'), checkIfExists: true)
                .map { f -> tuple(
                    f.name.replaceAll(/\.json(\.gz)?$/, ''), f) }
            lists = MANE_SELECT_LIST(gtf)
            ix = NIRVANA_INDEX(jsons, params.annotator_prefix)
            indexed = ix.indexed
            readerCounts = ix.counts
            fa = CODING_FILTER_NIRVANA(vcfs.join(check)
                .join(jsons, failOnMismatch: true), lists.protein_coding,
                hist)
        }
        else if( params.filter_a_source == 'annotation' ) {
            fa = CODING_FILTER(vcfs.join(check), gtf, hist)
            indexed = vcfs.map { s, _v -> tuple(s, [], []) }
            readerCounts = channel.empty()
        }
        else {
            error "--filter_a_source must be nirvana or annotation"
        }
        fb = PEDIGREE_FILTER(vcfs.join(fa.ids), ped, 'sv')
        // AnnotSV on the records Filter B kept (gnomAD-SV v4.1 through
        // its user files, and its benign layer); its last task writes the
        // map from record ID to these frequency annotations
        if( params.annotsv_env ) {
            sites = ANNOTSV_SITES(vcfs.join(fb.ids), 'annotsv')
            users = params.annotsv_user_files
                ? file(params.annotsv_user_files, checkIfExists: true) : []
            table = RUN_ANNOTSV(sites.vcf, params.annotsv_env,
                params.annotsv_annotations ?: '', params.annotsv_tx,
                params.annotsv_min_size, users,
                Math.round(params.same_allele_min_overlap * 100)).table
            coll = COLLECT_ANNOTSV(table.join(sites.records),
                params.annotsv_min_size, params.same_allele_min_overlap,
                params.same_allele_min_size_similarity,
                params.same_allele_insertion_distance,
                params.gnomad_sv_prefix)
            pop = coll.frequencies
            popCounts = sites.counts.mix(coll.counts)
        }
        else {
            ready = params.population_table
                ? file(params.population_table, checkIfExists: true) : []
            pop = fb.ids.map { s, _i -> tuple(s, ready) }
            popCounts = channel.empty()
        }
        // the population filter: AnnotSV's map and the JSON's own values
        pf = POPULATION_FILTER(fb.ids.join(pop).join(indexed))
        // STIX is asked about the records the population filter kept
        setRows = stixSetRows()
        if( params.stix_index || setRows ) {
            stixSites = STIX_SITES(vcfs.join(pf.ids), 'stix').vcf
        }
        if( params.stix_index ) {
            st = STIX_ANNOTATE(stixSites,
                file(params.stix_index, checkIfExists: true),
                file(need('stix_database'), checkIfExists: true),
                stixBeds(), params.stix_slop).vcf
        }
        else {
            st = fb.ids.map { s, _i -> tuple(s, []) }
        }
        if( setRows ) {
            setResults = STIX_SETS(stixSites, setRows)
            stSets = setResults.bundle
            stSetCounts = setResults.counts
        }
        else {
            stSets = fb.ids.map { s, _i -> tuple(s, [], '') }
            stSetCounts = channel.empty()
        }
        // the STIX filter: a row with the frequency evidence of every
        // record the population filter kept; only the tests named by
        // --frequency_decide_by (stix) drop a record
        freq = FREQUENCY_FILTER(fb.cohort.join(pf.ids).join(pop).join(st)
            .join(stSets).join(pf.table).join(vcfs), ped,
            params.frequency_decide_by)
        counts = readerCounts.mix(fa.counts, fb.counts, popCounts,
            pf.counts, stSetCounts, freq.counts)
        // the family evidence and the genotypes are those of the cohort
        // file as the caller reported them: a missing genotype stays
        // missing (no step fills it in)
        evidence = fb.evidence
        genotypes = vcfs.join(freq.ids)
        // the cohort's unaffected people as controls
        con = COHORT_CONTROLS(genotypes, ped)
        counts = counts.mix(con.counts)
        // PP1: only with both files
        if( params.pp1_vcf || params.pp1_ped ) {
            seg = PP1_SEGREGATION(freq.ids,
                file(need('pp1_vcf'), checkIfExists: true),
                file(need('pp1_ped'), checkIfExists: true))
            pp1 = seg.table
            counts = counts.mix(seg.counts)
        }
        else {
            pp1 = freq.ids.map { s, _i -> tuple(s, []) }
        }
        // ClinVar criteria from the JSON's ClinVar entries
        if( params.filter_a_source == 'nirvana' ) {
            cv = CLINVAR_CRITERIA(freq.ids.join(indexed))
            clinvar = cv.table
            counts = counts.mix(cv.counts)
        }
        else {
            clinvar = freq.ids.map { s, _i -> tuple(s, []) }
        }
        bp5 = params.bp5_table
            ? file(params.bp5_table, checkIfExists: true) : []
        // nmd_projector, the PriVA cache annotations and the class, on the
        // records the STIX filter kept. Without --nmd_repo the class step
        // still takes ready criteria tables (--criteria_table).
        classInput = evidence.join(freq.table).join(freq.ids).join(clinvar)
            .join(con.table).join(pp1)
        small = params.small_variant_tables
            ? channel.fromPath(params.small_variant_tables,
                checkIfExists: true).collect() : []
        // PriVA's partner tables (its pathogenic small variants), in place
        // of its family tables (user, 1 December 2026)
        if( params.small_variant_tables && params.priva_partner_tables ) {
            error "give --priva_partner_tables or --small_variant_tables, not both"
        }
        smallPartners = params.priva_partner_tables
            ? channel.fromPath(params.priva_partner_tables,
                checkIfExists: true).collect() : []
        classed = false
        // the expression tables of PRIVA_CACHE_ANNOTATION, for the ranking's pext
        expression = []
        if( params.nmd_repo ) {
            if( params.filter_a_source != 'nirvana' ) {
                error "the annotation tasks read the Nirvana JSON: " +
                    "--filter_a_source nirvana"
            }
            fasta = file(need('reference_fasta'), checkIfExists: true)
            // the splice sites of every isoform (--splice_site_map) and
            // SpliceVault's table (--splicevault_table) go to nmd_projector,
            // each only when given (the separate splice-site task was moved
            // into nmd_projector 0.8.0 on 28 November 2026), and the promoter
            // features (--promoter_bed, nmd_projector 0.9.0) for transcripts
            // lying wholly inside an inversion
            nmd = NMD_PROJECTOR(vcfs.join(freq.ids), fasta,
                file("${fasta}.fai", checkIfExists: true), gtf,
                need('nmd_env'), params.nmd_repo,
                params.splice_site_map
                    ? file(params.splice_site_map, checkIfExists: true) : [],
                params.splice_site_map
                    ? file("${params.splice_site_map}.tbi", checkIfExists: true) : [],
                params.splicevault_table
                    ? file(params.splicevault_table, checkIfExists: true) : [],
                params.splicevault_table
                    ? file("${params.splicevault_table}.tbi", checkIfExists: true) : [],
                params.promoter_bed
                    ? file(params.promoter_bed, checkIfExists: true) : [])
            // PS1 and PM5 (29 November 2026): Nirvana's own HGVSp first
            // (join-concepts); Ensembl VEP 116.3 (VEP_PROTEIN_CHANGE) only
            // for the kept records Nirvana gives none, with VEP's settings;
            // without them only Nirvana's
            if( params.known_changes && !params.vep_cache ) {
                error "PS1 and PM5 (--known_changes) need the protein change " +
                    "from VEP: --vep_env, --vep_cache, --vep_plugins and --vep_fasta"
            }
            def changes
            if( params.vep_cache ) {
                def vfasta = file(need('vep_fasta'), checkIfExists: true)
                vep = VEP_PROTEIN_CHANGE(vcfs.join(freq.ids).join(indexed), vfasta,
                    file("${vfasta}.fai", checkIfExists: true),
                    need('vep_env'), params.vep_cache, need('vep_plugins'))
                changes = vep.table
                counts = counts.mix(vep.counts)
            }
            else {
                changes = nmd.table.map { s, _t -> tuple(s, []) }
            }
            // PP3 and BP4 (29 November 2026): CADD-SV's PHRED of the kept
            // records, only with --cadd_sv_env (and its annotations and
            // images); privasv turns the records into intervals
            // (CADD_SV_INPUT), the task CADD_SV only runs CADD-SV, and
            // acmg-criteria matches the PHRED and judges PP3 and BP4;
            // without CADD-SV both are '.'
            def cadd
            if( params.cadd_sv_env ) {
                cin = CADD_SV_INPUT(vcfs.join(freq.ids))
                csv = CADD_SV(cin.bed, params.cadd_sv_env,
                    need('cadd_sv_annotations'), need('cadd_sv_images'))
                cadd = cin.records.join(csv.scores)
                counts = counts.mix(cin.counts, csv.counts)
            }
            else {
                cadd = nmd.table.map { s, _t -> tuple(s, [], []) }
            }
            tissues = (params.pext_tissues || params.cache_bundle)
                ? files(cache('pext_tissues', 'pext/tissues/*.bw')) : []
            ann = PRIVA_CACHE_ANNOTATION(
                nmd.table.join(changes).join(freq.ids).join(indexed).join(cadd),
                file(cache('domain_spans', 'Ensembl_Domain_Spans.tsv.gz'),
                    checkIfExists: true),
                file(cache('intolerant_list',
                    'PriVA_Intolerant_Domains.txt.gz'), checkIfExists: true),
                file(cache('domain_judgement',
                    'Domain_Function_Judgement.tsv.gz'),
                    checkIfExists: true),
                gtf,
                file(cache('pext_mean', 'pext/exp_prop_mean.bw'),
                    checkIfExists: true),
                tissues,
                file(cache('gene_gate', 'Gene_Gate.tsv.gz'),
                    checkIfExists: true),
                file(cache('exon_af', 'PriVA_ClinVar_Exon_AF.tsv.gz'),
                    checkIfExists: true),
                file(cache('repeats', 'ucsc.hg38.fasta.repeat.bed.gz'),
                    checkIfExists: true),
                pm1Regions(), knownChanges())
            criteria = ann.criteria.map { _s, f -> f }.collect()
            expression = ann.expression.map { _s, f -> f }.collect()
            counts = counts.mix(nmd.counts, ann.counts.flatten())
            classed = true
        }
        else if( params.criteria_table ) {
            criteria = channel.fromPath(params.criteria_table,
                checkIfExists: true).collect()
            classed = true
        }
        if( classed ) {
            // PriVA's hub for every SV x transcript row of all files, then
            // the class without the phase, the phase of all files together,
            // then the class again with BP2 and PM3
            // (without --gene_inheritance_cache or --cache_bundle no hub:
            // no row has an inheritance)
            hubTable = []
            if( params.gene_inheritance_cache || params.cache_bundle ) {
                hub = MECHANISM_HUB_TABLE(criteria)
                hubTable = hub.table
                counts = counts.mix(hub.counts)
            }
            draft = SV_CLASSIFY_BEFORE_PHASE(classInput, criteria, hubTable, bp5,
                [], 'Before_Phase')
            ph = SV_PHASE(draft.table.map { _s, f -> f }.collect(),
                genotypes.map { _s, v, _i -> v }.collect(), ped, small,
                smallPartners, params.workflow_name ?: 'SV')
            cls = SV_CLASSIFY(classInput, criteria, hubTable, bp5, ph.table, '')
            counts = counts.mix(ph.counts, cls.counts)
        }
        // PriVA's ranking per family over all files, one table per family
        if( classed && params.filter_a_source == 'nirvana' ) {
            rk = SV_RANK(cls.table.map { _s, f -> f }.collect(),
                expression,
                params.phenotype_genes_dir
                    ? file(params.phenotype_genes_dir, type: 'dir',
                        checkIfExists: true) : [],
                (params.dispensable_genes || params.cache_bundle)
                    ? file(cache('dispensable_genes',
                        'dispensable_gene_list.txt'), checkIfExists: true)
                    : [],
                params.relevant_genes
                    ? file(params.relevant_genes, checkIfExists: true) : [],
                con.table.map { _s, f -> f }.collect(),
                params.workflow_name ?: 'SV')
            counts = counts.mix(rk.counts)
        }
        WORKFLOW_REPORT(counts.collect(), params.workflow_name ?: 'SV')
    }
    else if( params.action == 'cnv_workflow' ) {
        // CNV records: join the chromosome files, sample check, Filter A,
        // Filter B (carriers from copy number), AnnotSV (ClinGen 2020
        // sections 1-4 and gnomAD-SV), STIX when given, frequency filter,
        // section 5 from the family and the class
        cat = CNV_CONCAT(channel.fromPath(need('cnv_vcf'),
            checkIfExists: true).collect(), params.cnv_stem)
        ped = file(need('ped'), checkIfExists: true)
        check = CHECK_SAMPLES(cat.vcf, ped).report
        fa = CODING_FILTER(cat.vcf.join(check),
            file(need('annotation'), checkIfExists: true), [])
        fb = PEDIGREE_FILTER(cat.vcf.join(fa.ids), ped, 'cnv')
        sites = ANNOTSV_SITES(cat.vcf.join(fb.ids), 'annotsv')
        users = params.annotsv_user_files
            ? file(params.annotsv_user_files, checkIfExists: true) : []
        table = RUN_ANNOTSV(sites.vcf, need('annotsv_env'),
            params.annotsv_annotations ?: '', params.annotsv_tx,
            params.annotsv_min_size, users,
            Math.round(params.same_allele_min_overlap * 100)).table
        coll = COLLECT_ANNOTSV(table.join(sites.records),
            params.annotsv_min_size, params.same_allele_min_overlap,
            params.same_allele_min_size_similarity,
            params.same_allele_insertion_distance, params.gnomad_sv_prefix)
        collected = coll.collected.map { x -> tuple(
            x.name.replaceAll(/_AnnotSV_Collected\.tsv$/, ''), x) }
        // the population filter (AnnotSV's benign layer and gnomAD-SV;
        // this workflow has no Nirvana reader), then STIX on its kept
        // records
        pf = POPULATION_FILTER(fb.ids.join(collected)
            .map { s, i, c -> tuple(s, i, c, [], []) })
        setRows = stixSetRows()
        if( params.stix_index || setRows ) {
            stixSites = STIX_SITES(cat.vcf.join(pf.ids), 'stix').vcf
        }
        if( params.stix_index ) {
            st = STIX_ANNOTATE(stixSites,
                file(params.stix_index, checkIfExists: true),
                file(need('stix_database'), checkIfExists: true),
                stixBeds(), params.stix_slop).vcf
        }
        else {
            st = fb.ids.map { s, _i -> tuple(s, []) }
        }
        if( setRows ) {
            setResults = STIX_SETS(stixSites, setRows)
            stSets = setResults.bundle
            stSetCounts = setResults.counts
        }
        else {
            stSets = fb.ids.map { s, _i -> tuple(s, [], '') }
            stSetCounts = channel.empty()
        }
        // this workflow keeps every test: the population filter's
        // verdict again, STIX and the cohort's own families
        freq = FREQUENCY_FILTER(fb.cohort.join(fb.ids).join(collected)
            .join(st).join(stSets).join(pf.table).join(cat.vcf), ped,
            'stix,gnomad_sv,population_filter,cohort')
        gate = params.gene_gate
            ? file(params.gene_gate, checkIfExists: true) : []
        cls = CNV_CLASSIFY(collected.join(fb.evidence).join(freq.ids), gate)
        WORKFLOW_REPORT(cat.counts.mix(fa.counts, fb.counts, sites.counts,
            coll.counts, pf.counts, stSetCounts, freq.counts,
            cls.counts).collect(),
            params.cnv_stem)
    }
    else if( params.action == 'tr_workflow' ) {
        // TR records: one merged cohort repeat VCF, sample check, STRchive
        // ranges, class per family
        tr = file(need('tr_vcf'), checkIfExists: true)
        stem = tr.name.replaceAll(/\.vcf(\.gz)?$/, '')
        vcf = channel.of(tuple(stem, tr))
        ped = file(need('ped'), checkIfExists: true)
        check = CHECK_SAMPLES(vcf, ped).report
        strchive = STRCHIVE_TABLE(file(need('strchive_json'),
            checkIfExists: true)).table
        cls = TR_CLASSIFY(vcf.join(check).map { s, x, _r -> tuple(s, x) },
            ped, strchive)
        WORKFLOW_REPORT(cls.counts.collect(), stem)
    }
    else if( params.action == 'keep_rows' ) {
        // the rows of one table whose ID column is in a list, for
        // example the nmd_projector rows of the records the frequency
        // filter kept, before the concept steps
        KEEP_ROWS(file(need('keep_rows_table'), checkIfExists: true),
            file(need('keep_rows_ids'), checkIfExists: true),
            params.keep_rows_column)
    }
    else if( params.action == 'sv_class' ) {
        // the class step of SV records on published tables: the family
        // evidence and frequency tables of sv_workflow, and the criteria
        // table of acmg_criteria for the same records
        rows = channel.of(tuple(need('sv_class_stem'),
            file(need('family_evidence'), checkIfExists: true),
            file(need('frequency_table'), checkIfExists: true),
            file(need('frequency_ids'), checkIfExists: true)))
        criteria = channel.fromPath(need('criteria_table'), checkIfExists: true).collect()
        hub = MECHANISM_HUB_TABLE(criteria)
        SV_CLASSIFY(rows.map { s, e, f, i ->
                tuple(s, e, f, i, [], [], []) },
            criteria, hub.table, [], [], '')
    }
    else if( params.action == 'stix_index' ) {
        // STIX index of public 1000 Genomes high-coverage samples
        samples = file(need('stix_samples'), checkIfExists: true)
        rows = channel.fromPath(samples)
            .splitCsv(header: true, sep: '\t')
            .map { r ->
                // STIX matches Alt_File to the index's base names
                if( r.Alt_File != "${r.Sample}.bed.gz" )
                    error "stix_samples: Alt_File of ${r.Sample} must " +
                        "be ${r.Sample}.bed.gz, not '${r.Alt_File}'"
                tuple(r.Sample, r.Cram_Url) }
        fasta = file(need('stix_fasta'), checkIfExists: true)
        beds = STIX_EXCORD(rows, fasta,
            file("${params.stix_fasta}.fai", checkIfExists: true)).bed
        index = STIX_GIGGLE_INDEX(beds.collect()).index
        STIX_SAMPLE_DATABASE(index, samples)
    }
    else if( params.action == 'stix_check' ) {
        // the evidence rule against a truth call set of the indexed
        // samples, per read threshold (sets stix_min_reads)
        truth = STIX_TRUTH_SUBSET(need('stix_truth_vcf'),
            file(need('stix_samples'), checkIfExists: true),
            params.stix_truth_stem)
        st = STIX_ANNOTATE_TRUTH(truth.sites,
            file(need('stix_index'), checkIfExists: true),
            file(need('stix_database'), checkIfExists: true),
            stixBeds(), params.stix_slop).vcf
        STIX_TRUTH_CHECK(st, truth.vcf)
    }
    else {
        error "Unknown --action '${params.action}'. Use " +
            "nirvana_reader, build_domain_spans, export_intolerant_list, " +
            "judge_domain_function, domain_lookup, expression_lookup, " +
            "join_concepts, export_clinvar_caches, build_gene_gate, " +
            "acmg_criteria, build_effect_cache, " +
            "build_large_clinvar_vcf, build_projected_effect_cache, " +
            "build_protein_change_cache, match_effect, " +
            "build_allele_cache, match_allele, build_gnomad_sv_files, " +
            "annotsv, sv_workflow, cnv_workflow, tr_workflow, keep_rows, " +
            "sv_class, stix_index or stix_check."
    }
}
