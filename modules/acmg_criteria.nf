// Tasks that match ACMG criteria from the concept table, by PriVA's rules
// (Rust program variant_judge). PriVA's ClinVar caches are read through
// PriVA's own program ("priva cache-export"), which must be on PATH for
// EXPORT_PRIVA_CLINVAR_CACHES.

process EXPORT_PRIVA_CLINVAR_CACHES {
    publishDir params.outdir, mode: 'copy'
    memory params.clinvar_export_memory

    input:
    path exon_af_cache
    path aa_cache
    path splice_cache

    output:
    path 'PriVA_ClinVar_Pathogenic_Transcripts.tsv', emit: transcripts
    path 'PriVA_ClinVar_Exon_AF.tsv.gz', emit: exon_af

    script:
    """
    priva cache-export clinvar_patho_exon_af_stat \\
        --input "${exon_af_cache}" --output - \\
        | variant_judge priva-clinvar-exons --lines - \\
            --out PriVA_ClinVar_Exon_AF.tsv.gz
    priva cache-export clinvar_aa_stat --input "${aa_cache}" --output - \\
        | variant_judge priva-clinvar-transcripts --source aa --lines - \\
            --out aa.tsv
    priva cache-export clinvar_splice_stat \\
        --input "${splice_cache}" --output - \\
        | variant_judge priva-clinvar-transcripts --source splice --lines - \\
            --out splice.tsv
    LC_ALL=C sort aa.tsv splice.tsv \\
        > PriVA_ClinVar_Pathogenic_Transcripts.tsv
    """
}

process BUILD_GENE_GATE {
    publishDir params.outdir, mode: 'copy'

    input:
    path annotation
    path clinvar_transcripts
    path priva_data

    output:
    path 'Gene_Gate.tsv', emit: gate
    path 'Gene_Gate_Counts.tsv', emit: counts

    script:
    def m = "${priva_data}/patho_mechanism"
    """
    variant_judge gene-gate \\
        --annotation "${annotation}" \\
        --clinvar-transcripts "${clinvar_transcripts}" \\
        --loeuf "${priva_data}/loeuf/loeuf_dataset_hg38.tsv.gz" \\
        --alphamissense-mean \\
            "${priva_data}/alphamissense/alphamissense_mean_score.tsv" \\
        --clingen-dosage \\
            "${priva_data}/clingen/gene_dosage_sensitivity.hg38.tsv" \\
        --nonlof-json \\
            "${m}/gene_nonlof_mechanism_curated_assertions.json.gz" \\
        --hpo-cache "${m}/hpo_condition_mechanism_cache.json.gz" \\
        --out Gene_Gate.tsv --counts Gene_Gate_Counts.tsv
    """
}

process ACMG_CRITERIA {
    tag "${concepts.simpleName}"
    publishDir params.outdir, mode: 'copy'

    input:
    path concepts
    path gene_gate
    path exon_af
    path repeats
    path annotsv

    output:
    path "${concepts.simpleName}_ACMG_Criteria.tsv", emit: table
    path "${concepts.simpleName}_ACMG_Criteria_Counts.tsv", emit: counts

    script:
    def scored = annotsv ? "--annotsv \"${annotsv}\"" : ''
    """
    variant_judge acmg-criteria \\
        --concepts "${concepts}" \\
        --gene-gate "${gene_gate}" \\
        --exon-af "${exon_af}" \\
        --repeats "${repeats}" ${scored} \\
        --out "${concepts.simpleName}_ACMG_Criteria.tsv" \\
        --counts "${concepts.simpleName}_ACMG_Criteria_Counts.tsv"
    """
}
