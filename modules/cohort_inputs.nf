// Cohort inputs of the CNV and TR workflows, with bcftools: the
// per-chromosome CNV files joined into one cohort VCF, the per-person
// repeat VCFs merged into one cohort VCF; and the STRchive loci file
// written as a table (Python standard library only).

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

process TR_MERGE {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    path people, stageAs: 'people/*'
    val stem
    tuple val(check_stem), path(check)

    output:
    tuple val(stem), path("${stem}.vcf.gz"), emit: vcf
    path "${stem}_Merge_Counts.tsv", emit: counts

    script:
    """
    : > list.txt
    mkdir -p bgzf
    for f in people/*.vcf.gz; do
        b="bgzf/\$(basename "\$f")"
        # FILTER is the default verdict: a locus a person's call failed
        # becomes a missing genotype for that person after the merge
        bcftools view -f PASS,. -Oz -o "\$b" "\$f"
        bcftools index -t "\$b"
        echo "\$b" >> list.txt
    done
    # -m all: one record per locus, whatever repeat alleles each person has
    bcftools merge -m all --file-list list.txt -Oz -o "${stem}.vcf.gz"
    printf 'count\\tvalue\\npeople_files\\t%s\\nloci\\t%s\\nsamples\\t%s\\n' \\
        "\$(wc -l < list.txt)" \\
        "\$(bcftools view -H "${stem}.vcf.gz" | wc -l)" \\
        "\$(bcftools query -l "${stem}.vcf.gz" | wc -l)" > "${stem}_Merge_Counts.tsv"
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

