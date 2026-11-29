// The annotation tasks of the SV workflow that run after the frequency
// filters, on the records those kept (user, 23 November 2026: "Then we can
// perform the NMD_projector inside a task. Then the domain hit and other
// PriVA cache ... reuse based annotation task. Then the SV-classify").

// nmd_projector (github.com/yangyxt/nmd_projector) on the kept records:
// each record's effect on every transcript of the chosen set, from the
// changed sequence. Its tools come from its own environment
// (params.nmd_env: bcftools, samtools, Liftoff, gffread, seqkit) and its
// checkout (params.nmd_repo: nmd_projector.sh and the built binary).
process NMD_PROJECTOR {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    cpus params.nmd_cpus
    memory params.nmd_memory
    time params.nmd_time

    input:
    tuple val(stem), path(vcf), path(ids)
    path fasta
    path fasta_index
    path annotation
    val nmd_env
    val nmd_repo

    output:
    tuple val(stem), path("${stem}_NMD_Projector.tsv"), emit: table
    path "${stem}_NMD_Projector.log", emit: log
    path "${stem}_NMD_Projector_Counts.tsv", emit: counts

    script:
    def bin = params.nmd_binary ?: "${nmd_repo}/target/release/nmd_projector"
    """
    export PATH="${nmd_env}/bin:\$PATH"
    # the kept records only, without genotypes
    bcftools view -G -i 'ID=@${ids}' -Oz -o kept.vcf.gz "${vcf}"
    bash "${nmd_repo}/nmd_projector.sh" -v kept.vcf.gz -f "${fasta}" \\
        -a "${annotation}" -g ${params.nmd_transcript_set} \\
        -t ${task.cpus} -b "${bin}" -o run
    # the start codon search and the stop_codon column are read downstream
    if ! head -1 run/nmd_projector.tsv | tr '\\t' '\\n' | grep -qx start_search; then
        echo "nmd_projector 0.5.0 or later is needed: \$("${bin}" --version)" >&2
        exit 1
    fi
    mv run/nmd_projector.tsv "${stem}_NMD_Projector.tsv"
    mv run/nmd_projector.log "${stem}_NMD_Projector.log"
    printf 'count\\tvalue\\nnmd_projector\\t%s\\nkept_records\\t%s\\nrows\\t%s\\n' \\
        "\$("${bin}" --version)" "\$(grep -c . "${ids}" || true)" \\
        "\$((\$(wc -l < "${stem}_NMD_Projector.tsv") - 1))" \\
        > "${stem}_NMD_Projector_Counts.tsv"
    """
}

// The splice sites of every isoform (Splice_Sites_GRCh38.bed.gz: GENCODE's
// transcripts, RefSeq and CHESS merged with IsoMatch, one line per site)
// against each kept record: the sites whose two canonical bases the record
// changes (affected; for a duplication, copied), with the transcripts that
// use them, and the sites within --splice_site_window bases outside it
// (nearby, unaffected) with their distance (bin/splice_site_annotation.sh).
process SPLICE_SITE_ANNOTATION {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    cpus 1
    memory '8 GB'
    time '4h'

    input:
    tuple val(stem), path(vcf), path(ids)
    path site_map
    path site_map_index
    val site_env

    output:
    tuple val(stem), path("${stem}_Splice_Sites.tsv"), emit: table
    path "${stem}_Splice_Sites_Counts.tsv", emit: counts

    script:
    """
    export PATH="${site_env}/bin:\$PATH"
    # the kept records only, without genotypes
    bcftools view -G -i 'ID=@${ids}' -Oz -o kept.vcf.gz "${vcf}"
    splice_site_annotation.sh -v kept.vcf.gz -s "${site_map}" \\
        -w ${params.splice_site_window} -o "${stem}_Splice_Sites.tsv"
    awk -F'\\t' 'NR > 1 { n++; if (\$6 > 0) a++; if (\$9 > 0) b++ }
        END { printf "count\\tvalue\\nsplice_site_records\\t%d\\nrecords_changing_a_splice_site\\t%d\\nrecords_with_nearby_splice_sites\\t%d\\n", n, a, b }' \\
        "${stem}_Splice_Sites.tsv" > "${stem}_Splice_Sites_Counts.tsv"
    """
}

// Everything that is looked up in caches made from PriVA's own caches
// (the bundle folder, see README), for the rows of the nmd_projector
// table: the protein domains a change hits and whether PriVA calls them
// functional or intolerant, the expression of the affected exons, the
// transcript values of the Nirvana JSON (read for these records through
// the index), and from all of them PriVA's criteria PVS1, PM4 and BP3.
process PRIVA_CACHE_ANNOTATION {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(nmd_table), path(ids), path(nirvana_json),
        path(nirvana_index)
    path domain_spans
    path intolerant_list
    path domain_judgement
    path annotation
    path pext_mean
    path pext_tissues, stageAs: 'tissues/*'
    path gene_gate
    path exon_af
    path repeats
    path pm1_regions

    output:
    tuple val(stem), path("${stem}_Domain_Lookup.tsv"), emit: domains
    tuple val(stem), path("${stem}_Expression_Lookup.tsv"), emit: expression
    tuple val(stem), path("${stem}_Concepts.tsv"), emit: concepts
    tuple val(stem), path("${stem}_ACMG_Criteria.tsv"), emit: criteria
    path "${stem}_*_Counts.tsv", emit: counts

    script:
    def pm1 = pm1_regions ? "--pm1-regions \"${pm1_regions}\"" : ''
    """
    tissue_args=()
    for f in tissues/*.bw; do
        if [ -e "\$f" ]; then
            tissue_args+=(--pext-tissue "\$f")
        fi
    done
    privasv nirvana-query --json "${nirvana_json}" \\
        --index "${nirvana_index}" --ids "${ids}" \\
        --per variants.transcripts \\
        --where ".source=${params.transcript_source}" \\
        --fields "\$(privasv nirvana-fields --for concepts)" \\
        --out nirvana_transcripts.tsv.gz \\
        --counts "${stem}_Concepts_Reader_Counts.tsv"
    privasv domain-lookup --nmd-table "${nmd_table}" \\
        --spans "${domain_spans}" --intolerant "${intolerant_list}" \\
        --judgement "${domain_judgement}" \\
        --out "${stem}_Domain_Lookup.tsv" \\
        --counts "${stem}_Domain_Lookup_Counts.tsv"
    privasv expression-lookup --nmd-table "${nmd_table}" \\
        --annotation "${annotation}" --pext-mean "${pext_mean}" \\
        --out "${stem}_Expression_Lookup.tsv" \\
        --counts "${stem}_Expression_Lookup_Counts.tsv" \\
        \${tissue_args[@]+"\${tissue_args[@]}"}
    privasv join-concepts --nmd-table "${nmd_table}" \\
        --nirvana-transcripts nirvana_transcripts.tsv.gz \\
        --biotypes "${params.biotypes}" \\
        --outside-consequences "${params.outside_consequences}" \\
        --domain-lookup "${stem}_Domain_Lookup.tsv" \\
        --expression-lookup "${stem}_Expression_Lookup.tsv" \\
        --out "${stem}_Concepts.tsv" \\
        --counts "${stem}_Concepts_Counts.tsv"
    privasv acmg-criteria --concepts "${stem}_Concepts.tsv" \\
        --gene-gate "${gene_gate}" --exon-af "${exon_af}" \\
        --repeats "${repeats}" ${pm1} \\
        --out "${stem}_ACMG_Criteria.tsv" \\
        --counts "${stem}_ACMG_Criteria_Counts.tsv"
    """
}

// PS3, BS3, PP5 and BP6 from the ClinVar entries the Nirvana JSON gives
// the kept records (read through the index).
process CLINVAR_CRITERIA {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(ids), path(nirvana_json), path(nirvana_index)

    output:
    tuple val(stem), path("${stem}_ClinVar_Criteria.tsv"), emit: table
    path "${stem}_ClinVar_Criteria_Counts.tsv", emit: counts

    script:
    """
    privasv nirvana-query --json "${nirvana_json}" \\
        --index "${nirvana_index}" --ids "${ids}" \\
        --fields "\$(privasv nirvana-fields --for clinvar)" \\
        --out nirvana_clinvar.tsv.gz
    privasv clinvar-criteria --nirvana-clinvar nirvana_clinvar.tsv.gz \\
        --min-mutual-overlap ${params.clinvar_min_mutual_overlap} \\
        --out "${stem}_ClinVar_Criteria.tsv" \\
        --counts "${stem}_ClinVar_Criteria_Counts.tsv"
    """
}

// The genes section of a Nirvana JSON as a small table: gnomAD
// constraint and ClinGen haploinsufficiency per gene, for the ranking.
// ---- PriVA's control counts, PP1 and phase (24 November 2026) ----
// The cohort's own unaffected people as controls (PriVA's fallback when no
// control VCF is given): allele counts per kept record, from the cohort
// VCF as the caller reported its genotypes.
process COHORT_CONTROLS {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(vcf), path(ids)
    path ped

    output:
    tuple val(stem), path("${stem}_Cohort_Controls.tsv"), emit: table
    path "${stem}_Cohort_Controls_Counts.tsv", emit: counts

    script:
    def keep = ids ? "--keep-ids \"${ids}\"" : ''
    """
    privasv cohort-controls --vcf "${vcf}" --ped "${ped}" ${keep} \\
        --out "${stem}_Cohort_Controls.tsv" \\
        --counts "${stem}_Cohort_Controls_Counts.tsv"
    """
}

// PriVA's co-segregation counts over a multi-family VCF (--pp1_vcf with
// --pp1_ped); the task exists only when both are given.
process PP1_SEGREGATION {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(ids)
    path pp1_vcf
    path pp1_ped

    output:
    tuple val(stem), path("${stem}_PP1_Segregation.tsv"), emit: table
    path "${stem}_PP1_Segregation_Counts.tsv", emit: counts

    script:
    """
    privasv pp1-segregation --vcf "${pp1_vcf}" --ped "${pp1_ped}" \\
        --keep-ids "${ids}" \\
        --out "${stem}_PP1_Segregation.tsv" \\
        --counts "${stem}_PP1_Segregation_Counts.tsv"
    """
}

// Cis or trans with a pathogenic variant of the same gene, for BP2 and PM3:
// the classed SV records of all cohort files against each other and, with
// --small_variant_tables, against the pathogenic small variants of the
// same people (PriVA's family tables).
process SV_PHASE {
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    path class_tables, stageAs: 'class/*'
    path vcfs, stageAs: 'vcf/*'
    path ped
    path small_variants, stageAs: 'small/*'
    val name

    output:
    path "${name}_SV_Phase.tsv", emit: table
    path "${name}_SV_Phase_Counts.tsv", emit: counts

    script:
    def small = small_variants
        ? "--small-variants small/* --small-variant-gene-column \"${params.small_variant_gene_column}\"" : ''
    """
    privasv sv-phase --class class/* --vcf vcf/* --ped "${ped}" ${small} \\
        --out "${name}_SV_Phase.tsv" \\
        --counts "${name}_SV_Phase_Counts.tsv"
    """
}

process GENE_VALUES {
    tag "${stem}"
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(nirvana_json), path(nirvana_index)

    output:
    path "${stem}_Gene_Values.tsv", emit: table

    script:
    """
    privasv nirvana-query --json "${nirvana_json}" \\
        --index "${nirvana_index}" --section genes \\
        --fields "\$(privasv nirvana-fields --for genes)" \\
        --out "${stem}_Gene_Values.tsv"
    """
}

// PriVA's ranking of the classed records per family, over all cohort
// files together, and the first candidate shortlist per family.
process SV_RANK {
    tag "${name}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    path class_tables, stageAs: 'class/*'
    path frequency_tables, stageAs: 'frequency/*'
    path gene_tables, stageAs: 'genes/*'
    path inheritance
    path phenotype_genes, stageAs: 'phenotype_genes'
    path dispensable_genes
    path relevant_genes
    path control_tables, stageAs: 'controls/*'
    val name

    output:
    path "${name}_SV_Ranked.tsv", emit: ranked
    path "${name}_SV_Candidates.tsv", emit: candidates
    path "${name}_SV_Rank_Counts.tsv", emit: counts

    script:
    def inh = inheritance ? "--inheritance \"${inheritance}\"" : ''
    def ph = phenotype_genes ? '--phenotype-genes-dir phenotype_genes' : ''
    def dis = dispensable_genes ? "--dispensable-genes \"${dispensable_genes}\"" : ''
    def rel = relevant_genes ? "--relevant-genes \"${relevant_genes}\"" : ''
    def con = control_tables ? '--controls controls/*' : ''
    """
    privasv sv-rank --class class/* --frequency frequency/* \\
        --genes genes/* ${inh} ${ph} ${dis} ${rel} ${con} \\
        --top ${params.rank_top} \\
        --out "${name}_SV_Ranked.tsv" \\
        --out-candidates "${name}_SV_Candidates.tsv" \\
        --counts "${name}_SV_Rank_Counts.tsv"
    """
}
