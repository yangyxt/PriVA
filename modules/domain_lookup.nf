// Tasks that test each lost stretch against the domain spans
// and judge which domains are functional.

process EXPORT_PRIVA_INTOLERANT_LIST {
    publishDir params.outdir, mode: 'copy'

    input:
    path intolerant_pickle

    output:
    path 'PriVA_Intolerant_Domains.txt.gz', emit: list

    script:
    """
    export_priva_intolerant_list.py \\
        --pickle "${intolerant_pickle}" \\
        --out PriVA_Intolerant_Domains.txt.gz
    """
}

process JUDGE_DOMAIN_FUNCTION {
    publishDir params.outdir, mode: 'copy'

    input:
    path spans
    path interpro_dir

    output:
    path 'Domain_Function_Judgement.tsv.gz', emit: judgement
    path 'Domain_Function_Judgement_Counts.tsv', emit: counts

    script:
    """
    judge_domain_function.py \\
        --spans "${spans}" \\
        --norm-map "${interpro_dir}/InterPro_domain_norm_map.json" \\
        --interpro-mapping \\
            "${interpro_dir}/Interpro_entry_mapping.pkl.gz" \\
        --curated \\
            "${interpro_dir}/curated_InterPro_func_domains.tsv.gz" \\
        --out Domain_Function_Judgement.tsv.gz \\
        --counts Domain_Function_Judgement_Counts.tsv
    """
}

process DOMAIN_LOOKUP {
    tag "${nmd_table.simpleName}"
    publishDir params.outdir, mode: 'copy'

    input:
    path nmd_table
    path spans
    path intolerant_list
    path judgement

    output:
    path "${nmd_table.simpleName}_Domain_Lookup.tsv", emit: table
    path "${nmd_table.simpleName}_Domain_Lookup_Counts.tsv", emit: counts

    script:
    """
    domain_lookup.py \\
        --nmd-table "${nmd_table}" \\
        --spans "${spans}" \\
        --intolerant "${intolerant_list}" \\
        --judgement "${judgement}" \\
        --out "${nmd_table.simpleName}_Domain_Lookup.tsv" \\
        --counts "${nmd_table.simpleName}_Domain_Lookup_Counts.tsv"
    """
}
