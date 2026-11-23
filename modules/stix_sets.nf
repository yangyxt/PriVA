// Extra STIX sample sets (--stix_sets, 23 November 2026): a table with one
// row per PART of an index, for indexes built in parts or held elsewhere.
// Each site is queried in every part, the parts of a set are joined per
// record (variant_judge stix-merge) and the frequency step reads the sets
// beside --stix_index. Columns:
//
//   set          name of the sample set (letters, digits, _)
//   role         filter: drops a record like --stix_index does
//                report: only adds its columns to the frequency table
//   min_reads    reads a sample needs to count as evidence
//   types        SV types its evidence can judge, for example DEL,DUP,INV,INS
//   people       table sample, person, counted (a person with two samples
//                counts once, only counted people enter), or . for none
//   part         name of the part
//   index        the part's GIGGLE index folder
//   evidence     the part's folder of evidence files
//   evidence_name   the folder name the index recorded for them
//   database     the part's STIX sample database
//   sample_column   column of the database with the sample name
//   slop         bases STIX searches on each side of a record's ends
//   copy_index   yes: STIX opens its index for writing, so a part that may
//                only be read is copied to --stix_copy_index_to first
//
// Paths are absolute and are not staged (an index holds hundreds of files);
// the container must see them (--stix_container_bind).

// The rows of --stix_sets as maps, checked; [] when it is not given.
def stixSetRows() {
    if( !params.stix_sets ) {
        return []
    }
    def table = file(params.stix_sets, checkIfExists: true)
    def lines = table.readLines().findAll { l -> l.trim() && !l.startsWith('#') }
    def head = lines[0].split('\t') as List
    def need = ['set', 'role', 'min_reads', 'types', 'people', 'part',
        'index', 'evidence', 'evidence_name', 'database', 'sample_column',
        'slop', 'copy_index']
    def missing = need - head
    if( missing ) {
        error "--stix_sets ${table.name}: missing columns ${missing.join(', ')}"
    }
    def rows = lines.drop(1).collect { l ->
        def f = l.split('\t', -1)
        def r = [:]
        head.eachWithIndex { h, i -> r[h] = i < f.size() ? f[i].trim() : '' }
        return r
    }
    if( !rows ) {
        error "--stix_sets ${table.name}: no rows"
    }
    rows.each { r ->
        need.each { c ->
            if( !r[c] ) {
                error "--stix_sets ${table.name}: ${c} is empty in a row of set '${r.set}'"
            }
        }
        if( !(r.set ==~ /[A-Za-z0-9_]+/) ) {
            error "--stix_sets: set name '${r.set}' may hold letters, digits and _ only"
        }
        if( !(r.role in ['filter', 'report']) ) {
            error "--stix_sets: role of ${r.set} must be filter or report"
        }
        ['min_reads', 'slop'].each { c ->
            if( !(r[c] ==~ /\d+/) ) {
                error "--stix_sets: ${c} of ${r.set} must be a whole number"
            }
        }
        ['index', 'evidence', 'database'].each { c ->
            if( !r[c].startsWith('/') || !file(r[c]).exists() ) {
                error "--stix_sets: ${c} of ${r.set} part ${r.part} does not exist: ${r[c]}"
            }
        }
        if( r.people != '.' && !file(r.people).exists() ) {
            error "--stix_sets: people table of ${r.set} does not exist: ${r.people}"
        }
        if( r.copy_index == 'yes' && !params.stix_copy_index_to ) {
            error "--stix_sets: ${r.set} part ${r.part} asks for a copy; give --stix_copy_index_to"
        }
    }
    rows.groupBy { r -> r.set }.each { s, part ->
        ['role', 'min_reads', 'types', 'people', 'slop', 'sample_column'].each { c ->
            if( part.collect { r -> r[c] }.unique().size() > 1 ) {
                error "--stix_sets: ${c} differs between the parts of ${s}"
            }
        }
        if( part.collect { r -> r.part }.unique().size() != part.size() ) {
            error "--stix_sets: a part of ${s} is listed twice"
        }
    }
    return rows
}

process STIX_ANNOTATE_PART {
    tag "${stem}:${set}.${row.part}"
    cpus params.stix_jobs
    memory params.stix_memory
    time params.stix_time

    input:
    tuple val(stem), path(sites), val(set), val(row)

    output:
    tuple val(stem), val(set), path("${stem}_${set}_${row.part}_STIX.vcf"), emit: vcf
    path "${stem}_${set}_${row.part}_STIX_Counts.tsv", emit: counts

    script:
    def image = params.stix_container ? "--container \"${params.stix_container}\"" : ''
    def bind = params.stix_container_bind ? "--bind \"${params.stix_container_bind}\"" : ''
    def own = row.copy_index == 'yes'
    def copy = own ? '--copy-index-to "$copy_dir"' : ''
    """
    if [ "${own}" = true ]; then
        copy_dir=\$(mktemp -d "${params.stix_copy_index_to}/stix_index_copy_XXXXXX")
        trap 'rm -rf "\$copy_dir"' EXIT
        trap 'exit 143' TERM
        trap 'exit 130' INT
    fi
    ln -s "${row.index}" stix_index
    ln -s "${row.evidence}" "${row.evidence_name}"
    cp "${row.database}" stix_database.db
    chmod u+w stix_database.db
    variant_judge stix-run --sites "${sites}" \\
        --out "${stem}_${set}_${row.part}_STIX.vcf" \\
        --index stix_index --beds "${row.evidence_name}" \\
        --beds-name "${row.evidence_name}" --database stix_database.db \\
        --slop ${row.slop} --sample-column ${row.sample_column} \\
        --jobs ${task.cpus} ${image} ${bind} ${copy} \\
        --counts "${stem}_${set}_${row.part}_STIX_Counts.tsv"
    """
}

process STIX_MERGE_PARTS {
    tag "${stem}:${set}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), val(set), path(parts, stageAs: 'parts/*'), val(expected)

    output:
    tuple val(stem), val(set), path("${stem}_${set}_STIX.vcf"), emit: vcf
    path "${stem}_${set}_STIX_Merge_Counts.tsv", emit: counts

    script:
    """
    variant_judge stix-merge --parts parts/* --expected-parts ${expected} \\
        --out "${stem}_${set}_STIX.vcf" \\
        --counts "${stem}_${set}_STIX_Merge_Counts.tsv"
    """
}

// sites: (stem, sites VCF); rows: the rows of --stix_sets.
// Per stem: the merged VCFs of its sets, and the rows of the frequency
// step's table as text.
workflow STIX_SETS {
    take:
    sites
    rows

    main:
    def count = rows.countBy { r -> r.set }
    def first = [:]
    rows.each { r -> if( !first.containsKey(r.set) ) first[r.set] = r }
    def order = first.keySet() as List
    parts = STIX_ANNOTATE_PART(sites.combine(channel.fromList(rows))
        .map { stem, vcf, row -> tuple(stem, vcf, row.set, row) })
    grouped = parts.vcf
        .map { stem, set, vcf -> tuple(groupKey([stem, set], count[set]), vcf) }
        .groupTuple()
        .map { key, vcfs ->
            def k = key.getGroupTarget()
            tuple(k[0], k[1], vcfs, count[k[1]])
        }
    merged = STIX_MERGE_PARTS(grouped)
    bundle = merged.vcf
        .map { stem, set, vcf -> tuple(groupKey(stem, order.size()), set, vcf) }
        .groupTuple()
        .map { key, _names, vcfs ->
            def stem = key.getGroupTarget()
            def lines = order.collect { s ->
                def r = first[s]
                [s, r.role, r.min_reads, r.types, r.people,
                    "sets/${stem}_${s}_STIX.vcf"].join('\t')
            }.join('\n')
            tuple(stem, vcfs, lines)
        }

    emit:
    bundle
    counts = parts.counts.mix(merged.counts)
}
