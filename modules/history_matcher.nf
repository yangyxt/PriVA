// Tasks of the pathogenic history concept: the two caches (built once
// per release) and the two matchers. All run the Rust program
// history_matcher (folder history_matcher/), which must be on PATH.

process BUILD_EFFECT_CACHE {
    tag "${release}"
    publishDir params.outdir, mode: 'copy'

    input:
    path vcfs, stageAs: 'clinvar_vcf/*'
    path transcripts
    val release
    val groups

    output:
    path "History_Effect_Cache_${release}.tsv.gz", emit: cache
    path "History_Effect_Cache_${release}_Counts.tsv", emit: counts

    script:
    def keep = transcripts ? "--transcripts \"${transcripts}\"" : ''
    """
    history_matcher effect-cache \\
        --vcf clinvar_vcf/* ${keep} \\
        --groups "${groups}" --release "${release}" \\
        --out "History_Effect_Cache_${release}.tsv.gz" \\
        --counts "History_Effect_Cache_${release}_Counts.tsv"
    """
}

process BUILD_LARGE_CLINVAR_VCF {
    tag "${release}"
    publishDir params.outdir, mode: 'copy'

    input:
    path summary
    path clinvar_vcf
    path fasta
    path fasta_index
    val release

    output:
    path "ClinVar_Large_Records_${release}.vcf", emit: vcf
    path "ClinVar_Large_Records_${release}_Counts.tsv", emit: counts

    script:
    """
    history_matcher large-records-vcf \\
        --summary "${summary}" --exclude-vcf "${clinvar_vcf}" \\
        --fasta "${fasta}" \\
        --out "ClinVar_Large_Records_${release}.vcf" \\
        --counts "ClinVar_Large_Records_${release}_Counts.tsv"
    """
}

process BUILD_PROJECTED_EFFECT_CACHE {
    tag "${label}"
    publishDir params.outdir, mode: 'copy'

    input:
    path tables, stageAs: 'nmd_projector/*'
    path allele_cache
    path transcripts
    val label
    val groups

    output:
    path "History_Projected_Effect_Cache_${label}.tsv.gz", emit: cache
    path "History_Projected_Effect_Cache_${label}_Counts.tsv", emit: counts

    script:
    def keep = transcripts ? "--transcripts \"${transcripts}\"" : ''
    """
    history_matcher projected-effect-cache \\
        --nmd-table nmd_projector/* --allele-cache "${allele_cache}" ${keep} \\
        --groups "${groups}" --label "${label}" \\
        --out "History_Projected_Effect_Cache_${label}.tsv.gz" \\
        --counts "History_Projected_Effect_Cache_${label}_Counts.tsv"
    """
}

// For PS1 and PM5 (29 November 2026): the confident pathogenic large ClinVar
// records with the protein change nmd_projector 0.10.0 projects for them, in
// the columns of PriVA's PM5 index plus the ClinVar VariationID, for
// acmg-criteria's --known-changes beside PriVA's own index.
process BUILD_PROTEIN_CHANGE_CACHE {
    tag "${label}"
    publishDir params.outdir, mode: 'copy'

    input:
    path tables, stageAs: 'nmd_projector/*'
    path summary
    path transcripts
    val label

    output:
    path "ClinVar_Large_Records_Protein_Changes_${label}.tsv.gz", emit: cache
    path "ClinVar_Large_Records_Protein_Changes_${label}_Counts.tsv", emit: counts

    script:
    def keep = transcripts ? "--transcripts \"${transcripts}\"" : ''
    """
    history_matcher protein-change-cache \\
        --nmd-table nmd_projector/* --summary "${summary}" ${keep} \\
        --out "ClinVar_Large_Records_Protein_Changes_${label}.tsv.gz" \\
        --counts "ClinVar_Large_Records_Protein_Changes_${label}_Counts.tsv"
    """
}

process MATCH_EFFECT {
    tag "${concepts.simpleName}"
    publishDir params.outdir, mode: 'copy'

    input:
    path concepts
    path caches, stageAs: 'cache/*'

    output:
    path "${concepts.simpleName}_History_Effect_Matches.tsv.gz", emit: matches
    path "${concepts.simpleName}_History_Effect_Summary.tsv", emit: summary
    path "${concepts.simpleName}_History_Effect_Counts.tsv", emit: counts

    script:
    """
    history_matcher match-effect \\
        --concepts "${concepts}" --cache cache/* \\
        --out "${concepts.simpleName}_History_Effect_Matches.tsv.gz" \\
        --summary "${concepts.simpleName}_History_Effect_Summary.tsv" \\
        --counts "${concepts.simpleName}_History_Effect_Counts.tsv"
    """
}

process BUILD_ALLELE_CACHE {
    tag "${release}"
    publishDir params.outdir, mode: 'copy'

    input:
    path summary
    path dgap_gvf
    path submissions
    val release
    val dgap_release

    output:
    path "History_Allele_Cache_${release}.tsv.gz", emit: cache
    path "History_Allele_Cache_${release}_Counts.tsv", emit: counts

    script:
    def dgap = dgap_gvf
        ? "--dgap-gvf \"${dgap_gvf}\" --clinvar-submissions \"${submissions}\" --dgap-release \"${dgap_release}\""
        : ''
    """
    history_matcher allele-cache \\
        --summary "${summary}" --release "${release}" ${dgap} \\
        --out "History_Allele_Cache_${release}.tsv.gz" \\
        --counts "History_Allele_Cache_${release}_Counts.tsv"
    """
}

process MATCH_ALLELE {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(stem), path(records)
    path cache

    output:
    path "${stem}_History_Allele_Matches.tsv.gz", emit: matches
    path "${stem}_History_Allele_Summary.tsv", emit: summary
    path "${stem}_History_Allele_Counts.tsv", emit: counts

    script:
    """
    history_matcher match-allele \\
        --records "${records}" --cache "${cache}" \\
        --out "${stem}_History_Allele_Matches.tsv.gz" \\
        --summary "${stem}_History_Allele_Summary.tsv" \\
        --counts "${stem}_History_Allele_Counts.tsv"
    """
}
