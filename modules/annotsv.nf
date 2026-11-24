// AnnotSV steps (user, 2026-11-16: "Yes, reuse it" for copy-number
// scoring; "We can let AnnotSV perform history by allele and history by
// impact annotations as well"). The reader's record table becomes a VCF,
// AnnotSV runs on it, and its scoring and history columns are collected
// per record. AnnotSV comes from params.annotsv_env, a conda prefix that
// holds AnnotSV and its annotations (on HGSC: mamba/envs/sv_annot).
// Population frequency (user, 2026-11-16: "Work PAF in background from
// AnnotSV"; then chose the benign layer plus gnomAD-SV v4.1, the revised
// TruVari same-allele rule, cohort counts as a separate column only):
// gnomAD-SV v4.1 sites from AnnotSV's bundle become AnnotSV user files,
// one per SV type, and the collector judges the sites AnnotSV reports.

process BUILD_GNOMAD_SV_USER_FILES {
    tag "${prefix}"
    publishDir params.outdir, mode: 'copy'
    memory params.gnomad_sv_memory

    input:
    path gnomad_bed
    path gnomad_header
    val insertion_distance
    val prefix

    output:
    path "gnomAD_SV_User_Files", emit: dir
    path "gnomAD_SV_User_Files_Counts.tsv", emit: counts

    script:
    """
    variant_judge gnomad-sv-files --bed "${gnomad_bed}" \\
        --header "${gnomad_header}" --prefix "${prefix}" \\
        --insertion-distance ${insertion_distance} \\
        --out-dir gnomAD_SV_User_Files \\
        --counts gnomAD_SV_User_Files_Counts.tsv
    """
}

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
    variant_judge annotsv-input --records "${records}" \\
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
    path user_files
    val overlap

    output:
    tuple val(stem), path("${stem}_AnnotSV.tsv"), emit: table
    path "${stem}_AnnotSV.log", emit: log

    script:
    def ann = annotations ?: "${annotsv_env}/share/AnnotSV"
    def users = user_files ? "${user_files}" : ''
    """
    if ! grep -q -v '^#' "${vcf}"; then
        # nothing to annotate: an empty table with the columns collected
        printf 'AnnotSV_ID\\tID\\tAnnotation_mode\\tSV_type\\tGene_name\\tGene_count\\tACMG_class\\tAnnotSV_ranking_score\\tAnnotSV_ranking_criteria\\tP_snvindel_nb\\tP_snvindel_phen\\n' > "${stem}_AnnotSV.tsv"
        echo "no records" > "${stem}_AnnotSV.log"
        exit 0
    fi
    ann="\$(cd "${ann}" && pwd -P)"
    if [ -n "${users}" ]; then
        # A private annotations folder: every entry of the bundle linked,
        # and the user files linked into Users/GRCh38 (AnnotSV reads user
        # files only there). Nothing in the bundle is changed.
        mkdir -p annotations/Annotations_Human/Users/GRCh38
        for entry in "\$ann"/*; do
            [ -e "\$entry" ] || continue
            [ "\$(basename "\$entry")" = Annotations_Human ] || \\
                ln -s "\$entry" annotations/
        done
        for entry in "\$ann"/Annotations_Human/*; do
            [ -e "\$entry" ] || continue
            [ "\$(basename "\$entry")" = Users ] || \\
                ln -s "\$entry" annotations/Annotations_Human/
        done
        for mode in "${users}"/*; do
            [ -d "\$mode" ] || continue
            ln -s "\$(cd "\$mode" && pwd -P)" \\
                annotations/Annotations_Human/Users/GRCh38/
        done
        ann="\$PWD/annotations"
    fi
    export PATH="${annotsv_env}/bin:\$PATH"
    # -overlap and -reciprocal act on user files only
    "${annotsv_env}/bin/AnnotSV" -SVinputFile "${vcf}" -outputDir . \\
        -outputFile "${stem}_AnnotSV.tsv" -genomeBuild GRCh38 \\
        -annotationsDir "\$ann" -tx ${tx} -annotationMode both \\
        -SVminSize ${min_size} -overlap ${overlap} -reciprocal 1 \\
        > "${stem}_AnnotSV.log" 2>&1
    test -s "${stem}_AnnotSV.tsv"
    """
}

process COLLECT_ANNOTSV {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(table), path(records)
    val min_size
    val min_overlap
    val min_size_similarity
    val insertion_distance
    val prefix

    output:
    path "${stem}_AnnotSV_Collected.tsv", emit: collected
    // the simple map from record ID to AnnotSV's population frequency
    // annotations, which the population filter reads
    tuple val(stem), path("${stem}_AnnotSV_Frequencies.tsv"), emit: frequencies
    path "${stem}_AnnotSV_Collected_Counts.tsv", emit: counts

    script:
    """
    variant_judge annotsv-collect --annotsv "${table}" --records "${records}" \\
        --min-size ${min_size} --gnomad-prefix "${prefix}" \\
        --min-overlap ${min_overlap} \\
        --min-size-similarity ${min_size_similarity} \\
        --insertion-distance ${insertion_distance} \\
        --out "${stem}_AnnotSV_Collected.tsv" \\
        --frequencies-out "${stem}_AnnotSV_Frequencies.tsv" \\
        --counts "${stem}_AnnotSV_Collected_Counts.tsv"
    """
}
