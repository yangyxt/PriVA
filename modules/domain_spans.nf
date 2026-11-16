// Tasks that build the table of protein domain spans.

process FETCH_ENSEMBL_CORE_TABLES {
    tag "${core_url}"

    input:
    val core_url

    output:
    path 'core_tables', emit: tables

    script:
    """
    mkdir core_tables
    for t in protein_feature translation transcript gene analysis \\
        analysis_description transcript_attrib attrib_type interpro
    do
        curl -sS -f --retry 3 -o "core_tables/\$t.txt.gz" \\
            "${core_url}/\$t.txt.gz"
    done
    curl -sS -f --retry 3 -o core_tables/CHECKSUMS \\
        "${core_url}/CHECKSUMS"
    # Ensembl's CHECKSUMS holds the output of 'sum': checksum, blocks.
    for t in protein_feature translation transcript gene analysis \\
        analysis_description transcript_attrib attrib_type interpro
    do
        want=\$(awk -v n="\$t.txt.gz" \\
            '\$3 == n { print \$1 + 0, \$2 + 0 }' core_tables/CHECKSUMS)
        got=\$(sum "core_tables/\$t.txt.gz" \\
            | awk '{ print \$1 + 0, \$2 + 0 }')
        if [ -z "\$want" ] || [ "\$want" != "\$got" ]; then
            echo "checksum mismatch: \$t.txt.gz" >&2
            exit 1
        fi
    done
    """
}

process BUILD_DOMAIN_SPANS {
    tag "${release}"
    publishDir params.outdir, mode: 'copy'

    input:
    path tables
    val release
    val drop_sources

    output:
    path "Ensembl_${release}_Domain_Spans.tsv.gz", emit: spans
    path "Ensembl_${release}_Domain_Spans_Counts.tsv", emit: counts

    script:
    """
    build_ensembl_domain_spans.py \\
        --tables "${tables}" \\
        --out "Ensembl_${release}_Domain_Spans.tsv.gz" \\
        --counts "Ensembl_${release}_Domain_Spans_Counts.tsv" \\
        --drop-sources "${drop_sources}"
    """
}
