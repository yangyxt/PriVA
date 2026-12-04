// Tasks that test each lost stretch against the domain spans
// and judge which domains are functional. They run the Rust program
// privasv; PriVA's own caches are read through PriVA's program
// ("priva cache-export", branch feature/nextflow-rust-migration), which
// must be on PATH for EXPORT_PRIVA_INTOLERANT_LIST and
// JUDGE_DOMAIN_FUNCTION.

process EXPORT_PRIVA_INTOLERANT_LIST {
    publishDir params.outdir, mode: 'copy'

    input:
    path intolerant_cache

    output:
    path 'PriVA_Intolerant_Domains.txt.gz', emit: list

    script:
    """
    priva cache-export all_intolerant_domains \\
        --input "${intolerant_cache}" --output - \\
        | privasv priva-intolerant-list --lines - \\
            --out PriVA_Intolerant_Domains.txt.gz
    """
}

// PriVA's PM1 regions (HCSeeker hotspots, missense-constrained regions of
// gnomAD) as a table for acmg-criteria --pm1-regions.
process EXPORT_PRIVA_PM1_REGIONS {
    publishDir params.outdir, mode: 'copy'

    input:
    path pm1_cache

    output:
    path 'PriVA_PM1_Regions.tsv.gz', emit: table

    script:
    """
    priva cache-export pm1_regions_pkl \\
        --input "${pm1_cache}" --output - \\
        | privasv priva-pm1-regions --lines - \\
            --out PriVA_PM1_Regions.tsv.gz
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
    priva cache-export interpro_mapping_pickle \\
        --input "${interpro_dir}/Interpro_entry_mapping.v1.rkyv" --output - \\
        | privasv domain-function \\
            --spans "${spans}" \\
            --norm-map "${interpro_dir}/InterPro_domain_norm_map.json" \\
            --interpro-lines - \\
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
    privasv domain-lookup \\
        --nmd-table "${nmd_table}" \\
        --spans "${spans}" \\
        --intolerant "${intolerant_list}" \\
        --judgement "${judgement}" \\
        --out "${nmd_table.simpleName}_Domain_Lookup.tsv" \\
        --counts "${nmd_table.simpleName}_Domain_Lookup_Counts.tsv"
    """
}
