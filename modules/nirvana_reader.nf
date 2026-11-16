// Tasks that read a Nirvana JSON file into flat tables.

process MANE_SELECT_LIST {
    publishDir params.outdir, mode: 'copy'

    input:
    path annotation

    output:
    path 'MANE_Select_Transcripts.txt', emit: ids

    script:
    """
    mane_select_list.py \\
        --annotation "${annotation}" \\
        --out MANE_Select_Transcripts.txt
    """
}

process NIRVANA_READER {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(nirvana_json)
    path mane_select_ids
    val transcript_set
    val biotypes
    val outside_consequences
    val annotator_prefix

    output:
    path "${stem}_Nirvana_Records.tsv.gz", emit: records
    path "${stem}_Nirvana_Rows.tsv.gz", emit: rows
    path "${stem}_Nirvana_Genes.tsv", emit: genes
    path "${stem}_Transcripts.txt", emit: transcripts
    path "${stem}_Nirvana_Reader_Counts.tsv", emit: counts

    script:
    def mane_arg = mane_select_ids ? "--mane-select-ids \"${mane_select_ids}\"" : ''
    """
    nirvana_reader.py \\
        --json "${nirvana_json}" \\
        --stem "${stem}" \\
        --transcript-set "${transcript_set}" \\
        --biotypes "${biotypes}" \\
        --outside-consequences "${outside_consequences}" \\
        --annotator-prefix "${annotator_prefix}" ${mane_arg}
    """
}
