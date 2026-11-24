// Tasks that read a Nirvana JSON file into flat tables. Both run the
// Rust program variant_judge (folder variant_judge/), which must be on PATH.

// Two transcript lists from the annotation: MANE Select (Nirvana marks
// it on RefSeq entries only) and the transcripts typed protein_coding
// (Nirvana's own type 'mRNA' also covers nonsense-mediated-decay,
// non-stop-decay and protein_coding_LoF transcripts).
process MANE_SELECT_LIST {
    publishDir params.outdir, mode: 'copy'

    input:
    path annotation

    output:
    path 'MANE_Select_Transcripts.txt', emit: ids
    path 'Protein_Coding_Transcripts.txt', emit: protein_coding

    script:
    """
    variant_judge transcript-lists \\
        --annotation "${annotation}" \\
        --out MANE_Select_Transcripts.txt \\
        --protein-coding-out Protein_Coding_Transcripts.txt
    """
}

// The index of a Nirvana JSON: where each record's line starts, so that
// later tasks read the records they need by jumping to them
// (variant_judge nirvana-query --index).
process NIRVANA_INDEX {
    tag "${stem}"
    // the index and its counts only: the JSON goes on to later tasks but
    // is not copied into the results
    publishDir params.outdir, mode: 'copy', pattern: '*_Nirvana_Index*'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(nirvana_json)
    val annotator_prefix

    output:
    tuple val(stem), path(nirvana_json), path("${stem}_Nirvana_Index.tsv.gz"), emit: indexed
    path "${stem}_Nirvana_Index_Counts.tsv", emit: counts

    script:
    """
    variant_judge nirvana-index --json "${nirvana_json}" \\
        --annotator-prefix "${annotator_prefix}" \\
        --out "${stem}_Nirvana_Index.tsv.gz" \\
        --counts "${stem}_Nirvana_Index_Counts.tsv"
    """
}

process NIRVANA_READER {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(nirvana_json)
    path mane_select_ids
    path protein_coding_ids
    val transcript_set
    val biotypes
    val outside_consequences
    val annotator_prefix

    output:
    path "${stem}_Nirvana_Records.tsv.gz", emit: records
    path "${stem}_Nirvana_Rows.tsv.gz", emit: rows
    path "${stem}_Nirvana_Genes.tsv", emit: genes
    // what Nirvana's data sources say about each record: one row per
    // record, one per record and source entry, one per distinct entry
    path "${stem}_Nirvana_Evidence.tsv.gz", emit: evidence
    path "${stem}_Nirvana_Evidence_Links.tsv.gz", emit: evidence_links
    path "${stem}_Nirvana_Evidence_Entries.tsv.gz", emit: evidence_entries
    path "${stem}_Transcripts.txt", emit: transcripts
    path "${stem}_Nirvana_Reader_Counts.tsv", emit: counts

    script:
    def mane_arg = mane_select_ids ? "--mane-select-ids \"${mane_select_ids}\"" : ''
    def coding_arg = protein_coding_ids ? "--protein-coding-ids \"${protein_coding_ids}\"" : ''
    """
    variant_judge nirvana-reader \\
        --json "${nirvana_json}" \\
        --stem "${stem}" \\
        --transcript-set "${transcript_set}" \\
        --biotypes "${biotypes}" \\
        --outside-consequences "${outside_consequences}" \\
        --annotator-prefix "${annotator_prefix}" \\
        --evidence-links "${params.evidence_links}" \\
        --min-mutual-overlap ${params.min_mutual_overlap} \\
        --min-inside-share ${params.min_inside_share} ${mane_arg} ${coding_arg}
    """
}
