// Tasks of the cohort workflows (SV, CNV, TR records), in run order:
// sample check, Filter A (protein-coding overlap or pathogenic history;
// for SV records from Nirvana's record table, for CNV records from the
// annotation file),
// Filter B (PriVA's pedigree filter, with the family evidence), sites
// files for STIX or AnnotSV, the population filter (the databases, before
// STIX), the frequency filter (again, with STIX), and the class steps.
// All run the Rust program privasv (folder privasv/), which
// must be on PATH.

process CHECK_SAMPLES {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(vcf)
    path ped

    output:
    tuple val(stem), path("${stem}_Sample_Check.tsv"), emit: report

    script:
    """
    privasv check-samples --ped "${ped}" --vcf "${vcf}" \\
        --out "${stem}_Sample_Check.tsv"
    """
}

process CODING_FILTER {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(vcf), path(check)
    path gtf
    path history_ids

    output:
    tuple val(stem), path("${stem}_Filter_A_Kept_IDs.txt"), emit: ids
    path "${stem}_Filter_A.tsv.gz", emit: table
    path "${stem}_Filter_A_Counts.tsv", emit: counts

    script:
    def hist = history_ids ? "--history-ids \"${history_ids}\"" : ''
    """
    privasv coding-filter --vcf "${vcf}" --gtf "${gtf}" ${hist} \\
        --out-ids "${stem}_Filter_A_Kept_IDs.txt" \\
        --out-table "${stem}_Filter_A.tsv" \\
        --counts "${stem}_Filter_A_Counts.tsv"
    gzip -n "${stem}_Filter_A.tsv"
    """
}

// Filter A from Nirvana's own overlap (user, 20 November 2026: "Yes,
// Nirvana first"): the Nirvana reader's record table of the same VCF.
process CODING_FILTER_NIRVANA {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(vcf), path(check), path(nirvana_json)
    path protein_coding_ids
    path history_ids

    output:
    tuple val(stem), path("${stem}_Filter_A_Kept_IDs.txt"), emit: ids
    path "${stem}_Filter_A.tsv.gz", emit: table
    path "${stem}_Filter_A_Counts.tsv", emit: counts

    // The reader takes, for every record, the transcript entries of the
    // JSON (variants[].transcripts[]: transcript, source, consequence);
    // the filter decides from them. Nothing else of the JSON is built.
    script:
    def hist = history_ids ? "--history-ids \"${history_ids}\"" : ''
    """
    set -o pipefail
    privasv nirvana-query --json "${nirvana_json}" \\
        --per variants.transcripts --keep-empty \\
        --where ".source=${params.transcript_source}" \\
        --fields "\$(privasv nirvana-fields --for coding_filter)" \\
        --counts "${stem}_Filter_A_Reader_Counts.tsv" \\
    | privasv coding-filter --vcf "${vcf}" \\
        --nirvana-transcripts - \\
        --protein-coding-ids "${protein_coding_ids}" \\
        --source "${params.transcript_source}" \\
        --outside-consequences "${params.outside_consequences}" ${hist} \\
        --out-ids "${stem}_Filter_A_Kept_IDs.txt" \\
        --out-table "${stem}_Filter_A.tsv" \\
        --counts "${stem}_Filter_A_Counts.tsv"
    gzip -n "${stem}_Filter_A.tsv"
    """
}

process PEDIGREE_FILTER {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(vcf), path(ids)
    path ped
    val kind

    output:
    tuple val(stem), path("${stem}_Filter_B_Kept_IDs.txt"), emit: ids
    tuple val(stem), path("${stem}_Family_Evidence.tsv.gz"), emit: evidence
    tuple val(stem), path("${stem}_Cohort_Counts.tsv.gz"), emit: cohort
    path "${stem}_Filter_B_Counts.tsv", emit: counts

    script:
    """
    privasv family --vcf "${vcf}" --ped "${ped}" --kind ${kind} \\
        --keep-ids "${ids}" \\
        --out-evidence "${stem}_Family_Evidence.tsv" \\
        --out-cohort "${stem}_Cohort_Counts.tsv" \\
        --out-ids "${stem}_Filter_B_Kept_IDs.txt" \\
        --counts "${stem}_Filter_B_Counts.tsv"
    gzip -n "${stem}_Family_Evidence.tsv" "${stem}_Cohort_Counts.tsv"
    """
}

process SITES_VCF {
    tag "${stem}"

    input:
    tuple val(stem), path(vcf), path(ids)
    val target

    output:
    tuple val(stem), path("${stem}_${target}_Sites.vcf"), emit: vcf
    tuple val(stem), path("${stem}_${target}_Records.tsv"), emit: records
    path "${stem}_${target}_Sites_Counts.tsv", emit: counts

    script:
    """
    privasv sites --vcf "${vcf}" --keep-ids "${ids}" --for ${target} \\
        --out "${stem}_${target}_Sites.vcf" \\
        --counts "${stem}_${target}_Sites_Counts.tsv"
    printf 'variant_id\\n' > "${stem}_${target}_Records.tsv"
    """
}

// The population filter (user, 23 November 2026: "insert a nextflow task
// before the STIX annotation, to just remove the gnomAD-SV or other
// database based high frequency (> 5%) variants (annotated by NirVanna and
// AnnotSV) ... If an SV is considered > 5% by any source, filter it out"):
// the records Filter B kept, judged by the collected AnnotSV table and the
// Nirvana reader's evidence tables, whichever are given. Only its kept
// records go to STIX.
process POPULATION_FILTER {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(ids), path(annotsv), path(nirvana_json),
        path(nirvana_index)

    output:
    tuple val(stem), path("${stem}_Population_Filter_Kept_IDs.txt"), emit: ids
    tuple val(stem), path("${stem}_Population_Filter.tsv.gz"), emit: table
    path "${stem}_Population_Filter_Counts.tsv", emit: counts

    // With a Nirvana JSON the reader first takes, for the records to judge
    // only (read by jumping through the index), the JSON's population
    // values: the record's own allele (variants[].gnomad, gnomad-exome,
    // topmed, oneKg) and the entries listed for a symbolic record
    // (gnomad[], oneKg[], gnomad-cnv[], decipher[]).
    script:
    def av = annotsv ? "--annotsv \"${annotsv}\"" : ''
    def nv = nirvana_json ? '--nirvana-values nirvana_values.tsv.gz' : ''
    def ix = nirvana_index ? "--index \"${nirvana_index}\"" : ''
    def json = nirvana_json ?: ''
    """
    if [ -n "${json}" ]; then
        privasv nirvana-query --json "${json}" ${ix} --ids "${ids}" \\
            --fields "\$(privasv nirvana-fields --for population_filter)" \\
            --out nirvana_values.tsv.gz \\
            --counts "${stem}_Population_Filter_Reader_Counts.tsv"
    fi
    privasv population-filter --keep-ids "${ids}" ${av} ${nv} \\
        --test ${params.frequency_test} --alpha ${params.frequency_alpha} \\
        --max-af ${params.max_population_af} \\
        --min-alleles ${params.population_min_alleles} \\
        --min-group-an ${params.min_group_an} \\
        --groups "${params.population_groups}" \\
        --min-record-share ${params.population_min_record_share} \\
        --reciprocal ${params.population_reciprocal} \\
        --use-failed-filter ${params.population_use_failed_filter} \\
        --sources "${params.population_sources}" \\
        --out-table "${stem}_Population_Filter.tsv" \\
        --out-ids "${stem}_Population_Filter_Kept_IDs.txt" \\
        --counts "${stem}_Population_Filter_Counts.tsv"
    gzip -n "${stem}_Population_Filter.tsv"
    """
}

// The frequency filter, after STIX (user, 23 November 2026: "after the
// STIX annotations, we can perform the PAF based filtration again (5%),
// this time include the STIX annotations"; then: "secondary PAF filter is
// only focused on the STIX annotations"): every record given gets a row
// with its frequency evidence; decide_by names the tests that may drop a
// record (the SV workflow: stix).
process FREQUENCY_FILTER {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(cohort), path(ids), path(population), path(stix),
        path(set_vcfs, stageAs: 'sets/*'), val(set_lines),
        path(population_filter), path(records_vcf, stageAs: 'records/*')
    path ped
    val decide_by

    output:
    tuple val(stem), path("${stem}_Frequency_Kept_IDs.txt"), emit: ids
    tuple val(stem), path("${stem}_Frequency.tsv.gz"), emit: table
    path "${stem}_Frequency_Counts.tsv", emit: counts

    script:
    def pop = population ? "--population \"${population}\"" : ''
    def sx = stix ? "--stix \"${stix}\"" : ''
    def ss = set_lines ? '--stix-sets sets.tsv' : ''
    def pf = population_filter ? "--population-filter \"${population_filter}\"" : ''
    // each record's type, size and notation, for the class step's choice of
    // frequency source (privasv 0.27.0)
    def rv = records_vcf ? "--records-vcf \"${records_vcf}\"" : ''
    """
    printf '%s\\n' 'set\trole\tmin_reads\ttypes\tpeople\tvcf' '${set_lines}' > sets.tsv
    privasv frequency --cohort "${cohort}" --keep-ids "${ids}" \\
        ${pop} ${sx} ${ss} ${pf} ${rv} --ped "${ped}" \\
        --max-population-af ${params.max_population_af} \\
        --min-group-an ${params.min_group_an} \\
        --max-stix-frequency ${params.max_stix_frequency} \\
        --stix-frequency-unit ${params.stix_frequency_unit} \\
        --stix-min-reads ${params.stix_min_reads} \\
        --max-cohort-families ${params.max_cohort_families} \\
        --decide-by "${decide_by}" \\
        --stix-test ${params.frequency_test} \\
        --stix-alpha ${params.frequency_alpha} \\
        --out-table "${stem}_Frequency.tsv" \\
        --out-ids "${stem}_Frequency_Kept_IDs.txt" \\
        --counts "${stem}_Frequency_Counts.tsv"
    gzip -n "${stem}_Frequency.tsv"
    """
}

// The class step runs twice in the SV workflow: once without the phase
// table (kind 'Before_Phase', not published), whose rows tell the phase
// step which records are pathogenic, and once with it (kind '', the
// published table).
process SV_CLASSIFY {
    tag "${stem}${kind ? ' ' + kind : ''}"
    publishDir params.outdir, mode: 'copy',
        saveAs: { f -> kind ? null : f }
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(evidence), path(frequency), path(ids),
        path(clinvar), path(controls), path(pp1)
    path criteria, stageAs: 'criteria/*'
    path hub
    path bp5
    path phase
    val kind

    output:
    tuple val(stem), path("${stem}_SV_Class${kind ? '_' + kind : ''}.tsv"), emit: table
    path "${stem}_SV_Class${kind ? '_' + kind : ''}_Counts.tsv", emit: counts

    script:
    // one row per record, transcript and family; the inheritance of each
    // row from MECHANISM_HUB (PriVA's hub)
    def inh = hub ? "--hub \"${hub}\"" : ''
    def cv = clinvar ? "--clinvar \"${clinvar}\"" : ''
    def b5 = bp5 ? "--bp5 \"${bp5}\"" : ''
    def con = controls ? "--controls \"${controls}\"" : ''
    def seg = pp1 ? "--pp1 \"${pp1}\"" : ''
    def ph = phase ? "--phase \"${phase}\"" : ''
    def out = "${stem}_SV_Class${kind ? '_' + kind : ''}"
    """
    privasv sv-class --evidence "${evidence}" --frequency "${frequency}" \\
        --keep-ids "${ids}" --criteria criteria/* ${inh} ${cv} ${b5} \\
        ${con} ${seg} ${ph} \\
        --out "${out}.tsv" --counts "${out}_Counts.tsv"
    """
}

process CNV_CLASSIFY {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(annotsv), path(evidence), path(ids)
    path gene_gate

    output:
    tuple val(stem), path("${stem}_CNV_Class.tsv"), emit: table
    // one prioritized table per family (privasv 0.26.0; user, 1 December
    // 2026: "Yes, build them"): class, then total points, then record
    path "${stem}_CNV_Prioritized_Per_Family", emit: per_family
    path "${stem}_CNV_Class_Counts.tsv", emit: counts

    script:
    def gate = gene_gate ? "--gene-gate \"${gene_gate}\"" : ''
    """
    privasv cnv-class --annotsv "${annotsv}" --evidence "${evidence}" \\
        --keep-ids "${ids}" ${gate} \\
        --out "${stem}_CNV_Class.tsv" --per-family-dir "${stem}_CNV_Prioritized_Per_Family" \\
        --counts "${stem}_CNV_Class_Counts.tsv"
    """
}

process TR_CLASSIFY {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(vcf)
    path ped
    path strchive

    output:
    tuple val(stem), path("${stem}_TR_Class.tsv"), emit: table
    path "${stem}_TR_Loci.tsv", emit: loci
    // one prioritized table per family (privasv 0.26.0; user, 1 December
    // 2026: "Yes, build them"): class, then locus
    path "${stem}_TR_Prioritized_Per_Family", emit: per_family
    path "${stem}_TR_Class_Counts.tsv", emit: counts

    script:
    """
    privasv tr-class --vcf "${vcf}" --ped "${ped}" --strchive "${strchive}" \\
        --max-cohort-families ${params.max_cohort_families} \\
        --out "${stem}_TR_Class.tsv" --out-loci "${stem}_TR_Loci.tsv" \\
        --per-family-dir "${stem}_TR_Prioritized_Per_Family" \\
        --counts "${stem}_TR_Class_Counts.tsv"
    """
}

process KEEP_ROWS {
    // the rows of a header-led table (plain or gzip) whose column
    // params.keep_rows_column holds one of the listed IDs, in the table's
    // order, with mawk (user, 23 November 2026: "use mawk, instead of
    // awk"). Each line is cut only up to the ID column: on 799,119 rows of
    // 38 columns mawk takes 1.0 s this way, GNU awk splitting every column
    // 2.6 s (HGSC job 1561513). The ID list is read before the table, so an
    // empty list keeps the header only; mawk 1.3.4 for macOS aborts on
    // FILENAME == ARGV[1], the usual test for the first file.
    tag "${table.simpleName}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    path table
    path ids
    val column

    output:
    path "${table.simpleName}_Kept.tsv", emit: table

    script:
    """
    keep_rows() {
        mawk -v ids="${ids}" -v col="${column}" '
            BEGIN {
                FS = "\\n"
                while ((got = (getline id < ids)) > 0) {
                    n = index(id, "\\t")
                    keep[n ? substr(id, 1, n - 1) : id]
                }
                if (got < 0) { print "cannot read " ids > "/dev/stderr"; exit 2 }
            }
            FNR == 1 {
                n = split(\$0, name, "\\t")
                for (i = 1; i <= n; i++) if (name[i] == col) c = i
                if (!c) { print "no column " col > "/dev/stderr"; exit 2 }
                print; next
            }
            {
                id = \$0
                for (i = 1; i < c; i++) {
                    n = index(id, "\\t")
                    if (!n) { id = ""; break }
                    id = substr(id, n + 1)
                }
                n = index(id, "\\t")
                if (n) id = substr(id, 1, n - 1)
                if (id in keep) print
            }' "\$1"
    }
    if [[ "${table}" == *.gz ]]; then
        gzip -dc "${table}" | keep_rows -
    else
        keep_rows "${table}"
    fi > "${table.simpleName}_Kept.tsv"
    """
}

process WORKFLOW_REPORT {
    tag "${name}"
    publishDir params.outdir, mode: 'copy'

    input:
    path counts, stageAs: 'counts/*'
    val name

    output:
    path "${name}_Workflow_Counts.tsv"

    script:
    """
    {
        printf 'table\\tcount\\tvalue\\n'
        for f in counts/*; do
            t=\$(basename "\$f" .tsv)
            tail -n +2 "\$f" | sed "s|^|\$t\\t|"
        done
    } > "${name}_Workflow_Counts.tsv"
    """
}
