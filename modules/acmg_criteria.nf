// Tasks that match ACMG criteria from the concept table, by PriVA's rules
// (Rust program privasv). PriVA's ClinVar caches are read through
// PriVA's own program ("priva cache-export"), which must be on PATH for
// EXPORT_PRIVA_CLINVAR_CACHES.

process EXPORT_PRIVA_CLINVAR_CACHES {
    publishDir params.outdir, mode: 'copy'
    memory params.clinvar_export_memory

    input:
    path exon_af_cache
    path aa_cache
    path splice_cache

    output:
    path 'PriVA_ClinVar_Pathogenic_Transcripts.tsv', emit: transcripts
    path 'PriVA_ClinVar_Exon_AF.tsv.gz', emit: exon_af

    script:
    """
    priva cache-export clinvar_patho_exon_af_stat \\
        --input "${exon_af_cache}" --output - \\
        | privasv priva-clinvar-exons --lines - \\
            --out PriVA_ClinVar_Exon_AF.tsv.gz
    priva cache-export clinvar_aa_stat --input "${aa_cache}" --output - \\
        | privasv priva-clinvar-transcripts --source aa --lines - \\
            --out aa.tsv
    priva cache-export clinvar_splice_stat \\
        --input "${splice_cache}" --output - \\
        | privasv priva-clinvar-transcripts --source splice --lines - \\
            --out splice.tsv
    LC_ALL=C sort aa.tsv splice.tsv \\
        > PriVA_ClinVar_Pathogenic_Transcripts.tsv
    """
}

process BUILD_GENE_GATE {
    publishDir params.outdir, mode: 'copy'

    input:
    path annotation
    path clinvar_transcripts
    path priva_data

    output:
    path 'Gene_Gate.tsv', emit: gate
    path 'Gene_Gate_Counts.tsv', emit: counts

    script:
    def m = "${priva_data}/patho_mechanism"
    """
    privasv gene-gate \\
        --annotation "${annotation}" \\
        --clinvar-transcripts "${clinvar_transcripts}" \\
        --loeuf "${priva_data}/loeuf/loeuf_dataset_hg38.tsv.gz" \\
        --alphamissense-mean \\
            "${priva_data}/alphamissense/alphamissense_mean_score.tsv" \\
        --clingen-dosage \\
            "${priva_data}/clingen/gene_dosage_sensitivity.hg38.tsv" \\
        --nonlof-json \\
            "${m}/gene_nonlof_mechanism_curated_assertions.json.gz" \\
        --hpo-cache "${m}/hpo_condition_mechanism_cache.json.gz" \\
        --out Gene_Gate.tsv --counts Gene_Gate_Counts.tsv
    """
}

// For PS1 and PM5 (29 November 2026): the HGVSp of the confident pathogenic
// missense entries of PriVA's PM5 index that PriVA's curated matcher
// (match_curated_nonlof_variant: GoFCards alleles by HGVSp, then HGVSc, then
// position) calls gain of function, for acmg-criteria's --gof-hgvsp (PM5
// rule 1b). PriVA's own program does the matching ("priva acmg-step", on
// PATH); with a transcript list only the entries of those transcripts.
process BUILD_GOF_LIST {
    publishDir params.outdir, mode: 'copy'
    memory params.clinvar_export_memory

    input:
    path pm5_index
    path transcripts
    path mechanism_json
    path hgnc_table

    output:
    path 'ClinVar_Gain_Of_Function_HGVSp.txt', emit: list
    path 'ClinVar_Gain_Of_Function_HGVSp_Counts.tsv', emit: counts

    script:
    def keep = transcripts ? "${transcripts}" : ''
    """
    gzip -cdf "${pm5_index}" | awk -F'\t' -v OFS='\t' -v list="${keep}" '
        BEGIN { if (list != "") { while ((getline t < list) > 0) { sub(/[.].*/, "", t); want[t] = 1 }; picked = 1 } }
        NR == 1 { for (i = 1; i <= NF; i++) c[\$i] = i
            print "gene_symbol", "hgvsp", "hgvsc", "chrom", "pos", "ref", "alt", "assembly", "key_type"; next }
        (!picked || (\$c["transcript"] in want)) && \$c["consequence"] ~ /(^|&)missense_variant(&|\$)/ {
            k = \$c["symbol"] OFS \$c["hgvsp"] OFS \$c["hgvsc"] OFS \$c["chrom"] OFS \$c["pos"] OFS \$c["ref"] OFS \$c["alt"]
            if (!(k in seen)) { seen[k] = 1; print k, "hg38", "auto" } }' > missense.tsv
    # the matcher needs a priva build with acmg-step (PriVA's Rust build); an
    # older build only prints its usage and stops with exit 2 (on HGSC
    # softwares/bin/priva, first on the default PATH: jobs 1568574, 1568595)
    if ! priva acmg-step --help > /dev/null 2>&1; then
        echo "BUILD_GOF_LIST: the priva on PATH (\$(command -v priva)) has no acmg-step; put the bin folder of PriVA's Rust build first on PATH" >&2
        exit 1
    fi
    # the backslash of the JSON tab is doubled in this file: a single one makes
    # Nextflow write a tab character, which JSON refuses inside a string
    # ("Invalid control character", checked with the Rust build)
    priva acmg-step table read --input missense.tsv \
        --kwargs '{"sep": "\\t", "dtype": "str", "keep_default_na": false}' --output missense.frame
    priva acmg-step gene_mechanism_variants match_curated_nonlof_variant \
        --input missense.frame --output matched.frame \
        --options '{"mechanism_json": "${mechanism_json}", "hgnc_table": "${hgnc_table}"}'
    priva acmg-step table write --input matched.frame --output matched.tsv
    # one answer per entry, in the same order: gain of function is gof_score 2
    awk -F'\t' 'NR == FNR { if (FNR > 1) h[FNR] = \$2; next }
        FNR == 1 { for (i = 1; i <= NF; i++) if (\$i == "gof_score") g = i
                   if (!g) { print "matched.tsv has no gof_score column" > "/dev/stderr"; exit 1 }; next }
        { n++; if (!(FNR in h)) { print "matched.tsv has more rows than missense.tsv" > "/dev/stderr"; exit 1 }
          if (\$g == 2) print h[FNR] }
        END { if (n != length(h)) { print "matched.tsv has " n " rows for " length(h) " entries" > "/dev/stderr"; exit 1 } }' \
        missense.tsv matched.tsv | sort -u > ClinVar_Gain_Of_Function_HGVSp.txt
    printf 'count\tvalue\nmissense_entries\t%s\ngain_of_function_hgvsp\t%s\n' \
        "\$((\$(wc -l < missense.tsv) - 1))" "\$(wc -l < ClinVar_Gain_Of_Function_HGVSp.txt)" \
        > ClinVar_Gain_Of_Function_HGVSp_Counts.tsv
    """
}

process ACMG_CRITERIA {
    tag "${concepts.simpleName}"
    publishDir params.outdir, mode: 'copy'

    input:
    path concepts
    path gene_gate
    path exon_af
    path repeats
    path annotsv
    path known_changes, stageAs: 'known/*'
    path gof_hgvsp
    // PP3 and BP4: the records table of CADD_SV_INPUT and CADD-SV's score
    // table (CADD_SV), or [] and []
    path cadd_sv_records
    path cadd_sv_scores

    output:
    path "${concepts.simpleName}_ACMG_Criteria.tsv", emit: table
    path "${concepts.simpleName}_ACMG_Criteria_Counts.tsv", emit: counts

    script:
    def scored = annotsv ? "--annotsv \"${annotsv}\"" : ''
    def gof = gof_hgvsp ? "--gof-hgvsp \"${gof_hgvsp}\"" : ''
    def cadd = (cadd_sv_records && cadd_sv_scores)
        ? "--cadd-sv-records \"${cadd_sv_records}\" --cadd-sv-scores \"${cadd_sv_scores}\"" : ''
    """
    # PS1 and PM5: each known-change file as its name (without .tsv.gz)=path
    known_args=()
    for f in known/*; do
        if [ -e "\$f" ]; then
            n=\$(basename "\$f"); known_args+=(--known-changes "\${n%%.tsv*}=\$f")
        fi
    done
    privasv acmg-criteria \\
        --concepts "${concepts}" \\
        --gene-gate "${gene_gate}" \\
        --exon-af "${exon_af}" \\
        --repeats "${repeats}" ${scored} ${gof} ${cadd} \\
        \${known_args[@]+"\${known_args[@]}"} \\
        --out "${concepts.simpleName}_ACMG_Criteria.tsv" \\
        --counts "${concepts.simpleName}_ACMG_Criteria_Counts.tsv"
    """
}
