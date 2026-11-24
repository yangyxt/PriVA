// The annotation tasks of the SV workflow that run after the frequency
// filters, on the records those kept (user, 23 November 2026: "Then we can
// perform the NMD_projector inside a task. Then the domain hit and other
// PriVA cache ... reuse based annotation task. Then the SV-classify").

// nmd_projector (github.com/yangyxt/nmd_projector) on the kept records:
// each record's effect on every transcript of the chosen set, from the
// changed sequence. Its tools come from its own environment
// (params.nmd_env: bcftools, samtools, Liftoff, gffread, seqkit) and its
// checkout (params.nmd_repo: nmd_projector.sh and the built binary).
process NMD_PROJECTOR {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    cpus params.nmd_cpus
    memory params.nmd_memory
    time params.nmd_time

    input:
    tuple val(stem), path(vcf), path(ids)
    path fasta
    path fasta_index
    path annotation
    val nmd_env
    val nmd_repo

    output:
    tuple val(stem), path("${stem}_NMD_Projector.tsv"), emit: table
    path "${stem}_NMD_Projector.log", emit: log
    path "${stem}_NMD_Projector_Counts.tsv", emit: counts

    script:
    def bin = params.nmd_binary ?: "${nmd_repo}/target/release/nmd_projector"
    """
    export PATH="${nmd_env}/bin:\$PATH"
    # the kept records only, without genotypes
    bcftools view -G -i 'ID=@${ids}' -Oz -o kept.vcf.gz "${vcf}"
    bash "${nmd_repo}/nmd_projector.sh" -v kept.vcf.gz -f "${fasta}" \\
        -a "${annotation}" -g ${params.nmd_transcript_set} \\
        -t ${task.cpus} -b "${bin}" -o run
    mv run/nmd_projector.tsv "${stem}_NMD_Projector.tsv"
    mv run/nmd_projector.log "${stem}_NMD_Projector.log"
    printf 'count\\tvalue\\nnmd_projector\\t%s\\nkept_records\\t%s\\nrows\\t%s\\n' \\
        "\$("${bin}" --version)" "\$(grep -c . "${ids}" || true)" \\
        "\$((\$(wc -l < "${stem}_NMD_Projector.tsv") - 1))" \\
        > "${stem}_NMD_Projector_Counts.tsv"
    """
}

// Everything that is looked up in caches made from PriVA's own caches
// (the bundle folder, see README), for the rows of the nmd_projector
// table: the protein domains a change hits and whether PriVA calls them
// functional or intolerant, the expression of the affected exons, the
// transcript values of the Nirvana JSON (read for these records through
// the index), and from all of them PriVA's criteria PVS1, PM4 and BP3.
process PRIVA_CACHE_ANNOTATION {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(nmd_table), path(ids), path(nirvana_json),
        path(nirvana_index)
    path domain_spans
    path intolerant_list
    path domain_judgement
    path annotation
    path pext_mean
    path pext_tissues, stageAs: 'tissues/*'
    path gene_gate
    path exon_af
    path repeats

    output:
    tuple val(stem), path("${stem}_Domain_Lookup.tsv"), emit: domains
    tuple val(stem), path("${stem}_Expression_Lookup.tsv"), emit: expression
    tuple val(stem), path("${stem}_Concepts.tsv"), emit: concepts
    tuple val(stem), path("${stem}_ACMG_Criteria.tsv"), emit: criteria
    path "${stem}_*_Counts.tsv", emit: counts

    script:
    """
    tissue_args=()
    for f in tissues/*.bw; do
        if [ -e "\$f" ]; then
            tissue_args+=(--pext-tissue "\$f")
        fi
    done
    variant_judge nirvana-query --json "${nirvana_json}" \\
        --index "${nirvana_index}" --ids "${ids}" \\
        --per variants.transcripts \\
        --where ".source=${params.transcript_source}" \\
        --fields "\$(variant_judge nirvana-fields --for concepts)" \\
        --out nirvana_transcripts.tsv.gz \\
        --counts "${stem}_Concepts_Reader_Counts.tsv"
    variant_judge domain-lookup --nmd-table "${nmd_table}" \\
        --spans "${domain_spans}" --intolerant "${intolerant_list}" \\
        --judgement "${domain_judgement}" \\
        --out "${stem}_Domain_Lookup.tsv" \\
        --counts "${stem}_Domain_Lookup_Counts.tsv"
    variant_judge expression-lookup --nmd-table "${nmd_table}" \\
        --annotation "${annotation}" --pext-mean "${pext_mean}" \\
        --out "${stem}_Expression_Lookup.tsv" \\
        --counts "${stem}_Expression_Lookup_Counts.tsv" \\
        \${tissue_args[@]+"\${tissue_args[@]}"}
    variant_judge join-concepts --nmd-table "${nmd_table}" \\
        --nirvana-transcripts nirvana_transcripts.tsv.gz \\
        --biotypes "${params.biotypes}" \\
        --outside-consequences "${params.outside_consequences}" \\
        --domain-lookup "${stem}_Domain_Lookup.tsv" \\
        --expression-lookup "${stem}_Expression_Lookup.tsv" \\
        --out "${stem}_Concepts.tsv" \\
        --counts "${stem}_Concepts_Counts.tsv"
    variant_judge acmg-criteria --concepts "${stem}_Concepts.tsv" \\
        --gene-gate "${gene_gate}" --exon-af "${exon_af}" \\
        --repeats "${repeats}" \\
        --out "${stem}_ACMG_Criteria.tsv" \\
        --counts "${stem}_ACMG_Criteria_Counts.tsv"
    """
}
