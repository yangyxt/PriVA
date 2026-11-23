// Task that reads pext over the coding bases each row affects.

process EXPRESSION_LOOKUP {
    tag "${nmd_table.simpleName}"
    publishDir params.outdir, mode: 'copy'

    input:
    path nmd_table
    path annotation
    path pext_mean
    path pext_tissues, stageAs: 'tissues/*'

    output:
    path "${nmd_table.simpleName}_Expression_Lookup.tsv", emit: table
    path "${nmd_table.simpleName}_Expression_Lookup_Counts.tsv", emit: counts

    script:
    """
    tissue_args=()
    for f in tissues/*.bw; do
        if [ -e "\$f" ]; then
            tissue_args+=(--pext-tissue "\$f")
        fi
    done
    variant_judge expression-lookup \\
        --nmd-table "${nmd_table}" \\
        --annotation "${annotation}" \\
        --pext-mean "${pext_mean}" \\
        --out "${nmd_table.simpleName}_Expression_Lookup.tsv" \\
        --counts "${nmd_table.simpleName}_Expression_Lookup_Counts.tsv" \\
        \${tissue_args[@]+"\${tissue_args[@]}"}
    """
}
