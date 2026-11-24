// STIX (Structural Variant Index, github.com/ryanlayer/stix): per-sample
// evidence of an SV in an index of discordant and split alignments.
// STIX_ANNOTATE adds STIX_ZERO and STIX_ONE (samples without and with at
// least one supporting alignment) and STIX_SAMPLE_DEPTH (each sample with
// evidence and its read count, from -v) to a sites VCF; the frequency
// step applies its own read threshold to those counts. The other three
// tasks build the index from public 1000 Genomes CRAMs streamed from
// Amazon S3: excord per sample, one GIGGLE index, and STIX's sample
// database. The sample table's Alt_File column must hold the bare file
// name <Sample>.bed.gz: STIX matches it to the base names in the index.
// Tools come from the stix-suite container (params.stix_container, an
// Apptainer or Singularity image of docker://zhengxc1993/stix-suite:1.0.1;
// without it the tools must be on PATH, as in the tests); samtools and
// bgzip from PATH. Nextflow stages inputs as links, and the container
// sees only the task folder, so params.stix_container_bind must name
// the host folder(s) that hold the work folder, the index and the
// database (comma-separated, passed to apptainer -B).

def stixRun() {
    if (!params.stix_container) return ''
    def bind = params.stix_container_bind ? "-B \"${params.stix_container_bind}\" " : ''
    return "apptainer exec ${bind}\"${params.stix_container}\" "
}

// STIX reloads its index for every site it queries (about 0.5 to 2
// sites per second; 2026-11-17 on HGSC), so variant_judge stix-run
// queries each distinct site once, in params.stix_jobs STIX processes at
// once, and writes every record with its site's STIX fields.
process STIX_ANNOTATE {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    cpus params.stix_jobs
    memory params.stix_memory
    time params.stix_time

    input:
    tuple val(stem), path(sites)
    path index, stageAs: 'stix_index'
    path database
    // the index names its evidence files as beds/<Sample>.bed.gz and
    // STIX reopens them for every query, so they sit beside it here
    path beds, stageAs: 'beds'
    val slop

    output:
    tuple val(stem), path("${stem}_STIX.vcf"), emit: vcf
    path "${stem}_STIX_Counts.tsv", emit: counts

    script:
    def image = params.stix_container ? "--container \"${params.stix_container}\"" : ''
    def bind = params.stix_container_bind ? "--bind \"${params.stix_container_bind}\"" : ''
    """
    variant_judge stix-run --sites "${sites}" --out "${stem}_STIX.vcf" \\
        --index stix_index --beds beds --database "${database}" \\
        --slop ${slop} --sample-column ${params.stix_sample_column} \\
        --jobs ${task.cpus} ${image} ${bind} \\
        --counts "${stem}_STIX_Counts.tsv"
    """
}

process STIX_EXCORD {
    tag "${sample}"
    publishDir "${params.outdir}/beds", mode: 'copy'
    cpus 4
    memory '8 GB'
    // a CRAM streamed over the network can break off: fail loudly
    // (pipefail) and try again rather than keep a truncated file
    errorStrategy { task.attempt <= 2 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
    tuple val(sample), val(url)
    path fasta
    path fasta_index

    output:
    path "${sample}.bed.gz", emit: bed

    script:
    // excord reads a pipe and writes a pipe, so it needs no bind (and
    // its script stays as it was when the index tasks were cached).
    def run = params.stix_container ? "apptainer exec \"${params.stix_container}\" " : ''
    """
    set -o pipefail
    samtools view -T "${fasta}" -b -u -@ 3 "${url}" ${params.stix_regions} \\
        | ${run}excord \\
            --discordantdistance ${params.stix_discordant_distance} \\
            --fasta "${fasta}" /dev/stdin \\
        | LC_ALL=C sort --buffer-size 2G -T . -k1,1 -k2,2n -k3,3n \\
        | bgzip -c > "${sample}.bed.gz"
    """
}

process STIX_GIGGLE_INDEX {
    publishDir params.outdir, mode: 'copy'
    // GIGGLE holds the index in memory while it builds: 104 samples
    // (15 GB of evidence files) peaked at 40 GB and ran 2 h 33 min
    // (HGSC job 1558375, 2026-11-17); 32 GB failed.
    memory '64 GB'

    input:
    path beds, stageAs: 'beds/*'

    output:
    path "stix_index", emit: index

    script:
    def run = stixRun()
    """
    ${run}giggle index -i "beds/*gz" \\
        -o stix_index -s -f
    """
}

process STIX_SAMPLE_DATABASE {
    publishDir params.outdir, mode: 'copy'

    input:
    path index, stageAs: 'stix_index'
    path samples

    output:
    path "STIX_Samples.ped.db", emit: database

    script:
    def run = stixRun()
    """
    ${run}stix -i stix_index \\
        -p "${samples}" -d STIX_Samples.ped.db -c 4
    """
}

// Calibration of the evidence rule (action stix_check): the genotypes of
// the indexed samples in a public SV call set (path or URL, read by
// bcftools; PASS DEL, DUP, INV and INS records; INFO kept as published,
// so AF is the whole call set's), STIX_ANNOTATE on its sites, and
// variant_judge stix-check per read threshold.
process STIX_TRUTH_SUBSET {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory '4 GB'
    time '6h'

    input:
    val truth
    path samples
    val stem

    output:
    tuple val(stem), path("${stem}_Sites.vcf"), emit: sites
    path "${stem}.vcf.gz", emit: vcf

    script:
    """
    set -o pipefail
    tail -n +2 "${samples}" | cut -f1 > indexed_samples.txt
    bcftools view -S indexed_samples.txt -I -f PASS \\
        -i 'INFO/SVTYPE="DEL" || INFO/SVTYPE="DUP" || INFO/SVTYPE="INV" || INFO/SVTYPE="INS"' \\
        -Oz -o "${stem}.vcf.gz" "${truth}"
    bcftools view -G "${stem}.vcf.gz" -Ov -o all_sites.vcf
    # at most stix_truth_sites_per_type sites per SV type, evenly spaced
    awk -F'\t' -v cap=${params.stix_truth_sites_per_type} '
        function ty(  m) { m = ";" \$8; sub(/.*;SVTYPE=/, "", m); sub(/;.*/, "", m); return m }
        NR == FNR { if (\$0 !~ /^#/) n[ty()]++; next }
        /^#/ { print; next }
        { t = ty(); k = (cap > 0 && n[t] > cap) ? n[t] / cap : 1
          if (c[t]++ >= next_at[t]) { print; next_at[t] += k } }
    ' all_sites.vcf all_sites.vcf > "${stem}_Sites.vcf"
    rm all_sites.vcf
    """
}

process STIX_TRUTH_CHECK {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory

    input:
    tuple val(stem), path(stix_vcf)
    path truth

    output:
    path "${stem}_STIX_Check.tsv", emit: table
    path "${stem}_STIX_Check_Counts.tsv", emit: counts

    script:
    // the check compares the share of samples with evidence: with the unit
    // 'alleles' the limit is the share of people that allele frequency
    // gives (1 - (1 - frequency)^2)
    def f = params.max_stix_frequency as double
    def share = params.stix_frequency_unit == 'alleles' ? 1 - (1 - f) * (1 - f) : f
    """
    variant_judge stix-check --stix "${stix_vcf}" --truth "${truth}" \\
        --max-reads ${params.stix_check_max_reads} \\
        --max-stix-share ${share} \\
        --max-population-af ${params.max_population_af} \\
        --out "${stem}_STIX_Check.tsv" \\
        --counts "${stem}_STIX_Check_Counts.tsv"
    """
}
