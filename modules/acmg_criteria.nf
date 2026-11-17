// Tasks that match ACMG criteria from the concept table.

process EXPORT_PRIVA_CLINVAR_CACHES {
    publishDir params.outdir, mode: 'copy'
    memory params.clinvar_export_memory

    input:
    path exon_af_pickle
    path aa_pickle
    path splice_pickle

    output:
    path 'PriVA_ClinVar_Pathogenic_Transcripts.tsv', emit: transcripts
    path 'PriVA_ClinVar_Exon_AF.tsv.gz', emit: exon_af

    script:
    """
    export_priva_clinvar_caches.py \\
        --exon-af-pickle "${exon_af_pickle}" \\
        --aa-pickle "${aa_pickle}" \\
        --splice-pickle "${splice_pickle}" \\
        --out-transcripts PriVA_ClinVar_Pathogenic_Transcripts.tsv \\
        --out-exon-af PriVA_ClinVar_Exon_AF.tsv.gz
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
    build_gene_gate.py \\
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
    acmg_criteria.py \\
        --concepts "${concepts}" \\
        --gene-gate "${gene_gate}" \\
        --exon-af "${exon_af}" \\
        --repeats "${repeats}" ${scored} \\
        --out "${concepts.simpleName}_ACMG_Criteria.tsv" \\
        --counts "${concepts.simpleName}_ACMG_Criteria_Counts.tsv"
    """
}
