// Task that joins the concept columns, one row per record and transcript.

process JOIN_CONCEPTS {
    tag "${nmd_table.simpleName}"
    publishDir params.outdir, mode: 'copy'

    input:
    path nmd_table
    path nirvana_rows
    path domain_lookup
    path expression_lookup
    path annotsv
    path protein_change

    output:
    path "${nmd_table.simpleName}_Concepts.tsv", emit: table
    path "${nmd_table.simpleName}_Concepts_Counts.tsv", emit: counts

    script:
    def population = annotsv ? "--annotsv \"${annotsv}\"" : ''
    // PS1 and PM5: the table of VEP_PROTEIN_CHANGE for these records
    def change = protein_change ? "--protein-change \"${protein_change}\"" : ''
    """
    privasv join-concepts ${population} ${change} \\
        --nmd-table "${nmd_table}" \\
        --nirvana-rows "${nirvana_rows}" \\
        --domain-lookup "${domain_lookup}" \\
        --expression-lookup "${expression_lookup}" \\
        --out "${nmd_table.simpleName}_Concepts.tsv" \\
        --counts "${nmd_table.simpleName}_Concepts_Counts.tsv"
    """
}
