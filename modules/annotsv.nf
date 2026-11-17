// AnnotSV steps (user, 2026-11-16: "Yes, reuse it" for copy-number
// scoring; "We can let AnnotSV perform history by allele and history by
// impact annotations as well"). The reader's record table becomes a VCF,
// AnnotSV runs on it, and its scoring and history columns are collected
// per record. AnnotSV comes from params.annotsv_env, a conda prefix that
// holds AnnotSV and its annotations (on HGSC: mamba/envs/sv_annot).

process RECORDS_TO_ANNOTSV_VCF {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(records)
    val min_size

    output:
    tuple val(stem), path("${stem}_AnnotSV_Input.vcf"), emit: vcf
    path "${stem}_AnnotSV_Input_Counts.tsv", emit: counts

    script:
    """
    records_to_annotsv_vcf.py --records "${records}" \\
        --min-size ${min_size} \\
        --out "${stem}_AnnotSV_Input.vcf" \\
        --counts "${stem}_AnnotSV_Input_Counts.tsv"
    """
}

process RUN_ANNOTSV {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.annotsv_memory

    input:
    tuple val(stem), path(vcf)
    val annotsv_env
    val annotations
    val tx
    val min_size

    output:
    tuple val(stem), path("${stem}_AnnotSV.tsv"), emit: table
    path "${stem}_AnnotSV.log", emit: log

    script:
    def ann = annotations ?: "${annotsv_env}/share/AnnotSV"
    """
    if ! grep -q -v '^#' "${vcf}"; then
        # nothing to annotate: an empty table with the columns collected
        printf 'AnnotSV_ID\\tID\\tAnnotation_mode\\tSV_type\\tGene_name\\tGene_count\\tACMG_class\\tAnnotSV_ranking_score\\tAnnotSV_ranking_criteria\\tP_snvindel_nb\\tP_snvindel_phen\\n' > "${stem}_AnnotSV.tsv"
        echo "no records" > "${stem}_AnnotSV.log"
        exit 0
    fi
    export PATH="${annotsv_env}/bin:\$PATH"
    "${annotsv_env}/bin/AnnotSV" -SVinputFile "${vcf}" -outputDir . \\
        -outputFile "${stem}_AnnotSV.tsv" -genomeBuild GRCh38 \\
        -annotationsDir "${ann}" -tx ${tx} -annotationMode both \\
        -SVminSize ${min_size} > "${stem}_AnnotSV.log" 2>&1
    test -s "${stem}_AnnotSV.tsv"
    """
}

process COLLECT_ANNOTSV {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(table)

    output:
    path "${stem}_AnnotSV_Collected.tsv", emit: collected
    path "${stem}_AnnotSV_Collected_Counts.tsv", emit: counts

    script:
    """
    collect_annotsv.py --annotsv "${table}" \\
        --out "${stem}_AnnotSV_Collected.tsv" \\
        --counts "${stem}_AnnotSV_Collected_Counts.tsv"
    """
}
