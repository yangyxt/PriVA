// Cohort inputs of the CNV and TR workflows: the per-chromosome CNV files
// joined into one cohort VCF (bcftools), and the STRchive loci file and
// PriVA's condition cache written as tables (variant_judge). The cohort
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
    variant_judge strchive-table --json "${loci_json}" \\
        --out STRchive_Loci.tsv
    """
}

process GENE_INHERITANCE_TABLE {
    publishDir params.outdir, mode: 'copy'

    input:
    path cache

    output:
    path "Gene_Inheritance.tsv", emit: table

    script:
    // PriVA's condition cache (hpo_condition_mechanism_cache.json.gz),
    // summed per gene: a flag is set when any retained condition of the
    // gene has it; scope review when any condition is kept for review
    """
    variant_judge gene-inheritance --json "${cache}" \\
        --out Gene_Inheritance.tsv
    """
}

