// CADD-SV v2.0 for PP3 and BP4 of SV records (29 November 2026).
//
// The user, 29 November 2026: "The CADD-SV running can be a isolated
// nextflow task, but the BP4 and PP3 matching and parsing from CADD-SV
// output should be integrated into PriVA-SV rust bin." Two tasks:
//   CADD_SV_INPUT  privasv cadd-sv-input: each kept record of one cohort
//                  file as the interval CADD-SV scores (the rules are in
//                  privasv/src/cadd_sv.rs); CADD-SV's input BED, one line
//                  per interval and type, and the records table (record ID,
//                  interval, type, size, status)
//   CADD_SV        runs CADD-SV on that BED and nothing else: CADD-SV's own
//                  score table, gzipped
// acmg-criteria (task PRIVA_CACHE_ANNOTATION) reads both tables, matches
// each record's PHRED by its interval and type, and judges PP3 and BP4.
//
// Tool: CADD-SV v2.0 (Kircher lab, MIT licence; bioconda caddsv 2.0.4;
// Catona and Kircher, bioRxiv 10.64898/2026.07.08.736040), coordinate
// scoring only. `caddsv run` starts its own Snakemake (the package declares
// Snakemake < 9), whose rules run in the authors' three Apptainer images
// (preprocessing, sv, training). The SegmentNT modes (licence CC BY-NC-SA)
// are never used. The rules see only the output folder, the workflow and
// the annotations, so temporary files go inside the output folder (a Slurm
// node's own temp folder is not mounted there: HGSC job 1568599).

process CADD_SV_INPUT {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(cohort), path(ids)

    output:
    tuple val(stem), path("${stem}_CADD_SV_Input.bed"), emit: bed
    tuple val(stem), path("${stem}_CADD_SV_Records.tsv"), emit: records
    path "${stem}_CADD_SV_Input_Counts.tsv", emit: counts

    script:
    """
    privasv cadd-sv-input --vcf "${cohort}" --ids "${ids}" \\
        --bed "${stem}_CADD_SV_Input.bed" \\
        --records "${stem}_CADD_SV_Records.tsv" \\
        --counts "${stem}_CADD_SV_Input_Counts.tsv"
    """
}

// Inputs: the BED of CADD_SV_INPUT; the folder of the caddsv environment
// (its bin holds caddsv); CADD-SV's annotation folder; the folder of the
// three Apptainer images. An empty BED gives an empty score table.
process CADD_SV {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    cpus params.cadd_sv_cpus
    memory params.cadd_sv_memory
    time params.cadd_sv_time

    input:
    tuple val(stem), path(bed)
    val caddsv_env
    val annotations
    val images

    output:
    tuple val(stem), path("${stem}_CADD_SV_Scores.tsv.gz"), emit: scores
    path "${stem}_CADD_SV_Counts.tsv", emit: counts

    script:
    """
    export PATH="${caddsv_env}/bin:\$PATH"
    if [ -s "${bed}" ]; then
        mkdir -p cadd_sv_run/tmp
        export TMPDIR="\$PWD/cadd_sv_run/tmp"
        caddsv run "${bed}" --annotations-dir "${annotations}" \\
            --output-dir "\$PWD/cadd_sv_run" --threads ${task.cpus} \\
            --use-apptainer --apptainer-prefix "${images}"
        gzip -n -c "cadd_sv_run/scored/${bed.baseName}_score.tsv" > "${stem}_CADD_SV_Scores.tsv.gz"
    else
        printf '' | gzip -n > "${stem}_CADD_SV_Scores.tsv.gz"
    fi
    sent=\$(wc -l < "${bed}" | tr -d ' ')
    scored=\$(gzip -dc "${stem}_CADD_SV_Scores.tsv.gz" | grep -c -v -e '^#' -e '^\$' || true)
    {
        printf 'item\\tvalue\\n'
        printf 'caddsv_version\\t%s\\n' "\$(caddsv --version)"
        printf 'intervals_sent\\t%s\\n' "\$sent"
        printf 'intervals_scored\\t%s\\n' "\$scored"
    } > "${stem}_CADD_SV_Counts.tsv"
    if [ "\$sent" != "\$scored" ]; then
        echo "CADD-SV scored \$scored of \$sent intervals" >&2
        exit 1
    fi
    """
}
