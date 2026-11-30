// Cohort inputs of the CNV and TR workflows: the per-chromosome CNV files
// joined into one cohort VCF (bcftools), and the STRchive loci file and
// PriVA's condition cache written as tables (privasv). The cohort
// repeat VCF is merged before this pipeline (user, 23 November 2026: "the
// per-person repeat file merge should not happen inside the annotation").

process CNV_CONCAT {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    path parts, stageAs: 'parts/*'
    val stem

    output:
    tuple val(stem), path("${stem}.vcf.gz"), emit: vcf
    path "${stem}_Concat_Counts.tsv", emit: counts

    script:
    """
    ls parts/*.vcf.gz | sort -V > parts.txt
    bcftools concat --file-list parts.txt -Oz -o "${stem}.vcf.gz"
    printf 'count\\tvalue\\nparts\\t%s\\nrecords\\t%s\\n' \\
        "\$(wc -l < parts.txt)" \\
        "\$(bcftools view -H "${stem}.vcf.gz" | wc -l)" > "${stem}_Concat_Counts.tsv"
    """
}

process STRCHIVE_TABLE {
    publishDir params.outdir, mode: 'copy'

    input:
    path loci_json

    output:
    path "STRchive_Loci.tsv", emit: table

    script:
    """
    privasv strchive-table --json "${loci_json}" \\
        --out STRchive_Loci.tsv
    """
}

process MECHANISM_HUB {
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    path criteria, stageAs: 'criteria/*'
    path condition_cache
    path hgnc_table
    path clingen_dosage
    path loeuf_table

    output:
    path "Mechanism_Hub.tsv", emit: table
    path "Mechanism_Hub_Counts.tsv", emit: counts

    script:
    // PriVA's gene-condition hub copied into privasv (src/hub; user, 29
    // November 2026): for every SV x transcript row of the criteria tables
    // the effect (LoF by default; in-frame lengthening, where loss and gain
    // of function are both possible, read as PriVA's "uncertain"; unknown
    // where the consequence could not be judged), the
    // gene's conditions that effect reaches, and the row's inheritance and
    // penetrance, which every inheritance-based criterion reads. PriVA's own
    // files: the condition cache, the HGNC table, the hg19 ClinGen dosage
    // table and the LOEUF table (PriVA data/)
    """
    privasv mechanism-hub --criteria criteria/* \\
        --condition-cache "${condition_cache}" --hgnc-table "${hgnc_table}" \\
        --clingen-dosage "${clingen_dosage}" --loeuf-table "${loeuf_table}" \\
        --out Mechanism_Hub.tsv --counts Mechanism_Hub_Counts.tsv
    """
}

