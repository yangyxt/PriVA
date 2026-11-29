#!/usr/bin/env bash
# clinvar_protein_changes.sh: the confident pathogenic large ClinVar records
# with the protein change Ensembl VEP writes for them (the rows of
# vep_protein_change.sh on the large-record VCF), in the 13 columns of PriVA's
# PM5 index plus the ClinVar VariationID and the record's end, for
# acmg-criteria's --known-changes beside PriVA's own index (PS1 and PM5 of
# SV rows; user, 29 November 2026: "Check, then switch").
#
# "Confident" is PriVA's rule: the classification holds Pathogenic with two
# stars or more, or is exactly Likely_pathogenic with three or more; the
# summary table's text is put in the VCF's spelling (spaces to underscores)
# first, and the first GRCh38 row of a VariationID counts. A row without an
# HGVSp, or of a transcript outside -t (IDs with or without version), is left
# out. Counted in -k.
#
# Usage: clinvar_protein_changes.sh -r ROWS.tsv[.gz] -s variant_summary.txt.gz
#            -o OUT.tsv.gz [-t TRANSCRIPTS] [-k COUNTS.tsv]
set -euo pipefail

usage() { sed -n '2,17p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-2}"; }
ROWS="" SUMMARY="" OUT="" TRANSCRIPTS="" COUNTS=""
while getopts "r:s:o:t:k:h" opt; do
    case $opt in
        r) ROWS=$OPTARG ;;
        s) SUMMARY=$OPTARG ;;
        o) OUT=$OPTARG ;;
        t) TRANSCRIPTS=$OPTARG ;;
        k) COUNTS=$OPTARG ;;
        h) usage 0 ;;
        *) usage ;;
    esac
done
[[ -n $ROWS && -n $SUMMARY && -n $OUT ]] || usage
for f in "$ROWS" "$SUMMARY" ${TRANSCRIPTS:+"$TRANSCRIPTS"}; do
    [[ -s $f ]] || { echo "clinvar_protein_changes.sh: missing or empty: $f" >&2; exit 1; }
done
W=$(mktemp -d "${TMPDIR:-.}/clinvar_protein_changes_XXXXXX")
trap 'rm -rf "$W"' EXIT

# ClinVar VariationID -> classification and review status, GRCh38 rows
gzip -dc -f "$SUMMARY" | awk -F'\t' -v OFS='\t' '
    NR == 1 { sub(/^#/, ""); for (i = 1; i <= NF; i++) h[$i] = i
              if (!h["Assembly"] || !h["VariationID"] || !h["ClinicalSignificance"] || !h["ReviewStatus"]) {
                  print "the summary table lacks Assembly, VariationID, ClinicalSignificance or ReviewStatus" > "/dev/stderr"
                  exit 1 }
              next }
    $(h["Assembly"]) == "GRCh38" && !($(h["VariationID"]) in seen) {
        id = $(h["VariationID"]); seen[id] = 1
        s = $(h["ClinicalSignificance"]); r = $(h["ReviewStatus"])
        gsub(/^ +| +$/, "", s); gsub(/ /, "_", s); gsub(/^ +| +$/, "", r); gsub(/ /, "_", r)
        print id, s, r }' > "$W/class.tsv"
if [[ -n $TRANSCRIPTS ]]; then
    awk '{ sub(/\..*/, "", $1); if ($1 != "") print $1 }' "$TRANSCRIPTS" > "$W/wanted.txt"
else
    : > "$W/wanted.txt"
fi
{
    printf 'transcript\tprotein_position\thgvsp\tconsequence\tnmd\tsymbol\thgvsc\tchrom\tpos\tref\talt\tclnsig\tclnrevstat\tclinvar_id\tend\n'
    gzip -dc -f "$ROWS" | awk -F'\t' -v OFS='\t' -v c="$W/counts.tsv" -v any="$([[ -n $TRANSCRIPTS ]] && echo 0 || echo 1)" '
        FILENAME == ARGV[1] { cs[$1] = $2; rv[$1] = $3; next }
        FILENAME == ARGV[2] { wanted[$1] = 1; next }
        FNR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        { n["rows_read"]++
          tx = $(col["transcript_id"]); split(tx, t, ".")
          if (!any && !(t[1] in wanted)) { n["left_out_other_transcript"]++; next }
          h = $(col["hgvsp"]); if (h == "." || h == "") { n["left_out_without_hgvsp"]++; next }
          id = $(col["variant_id"])
          if (!(id in cs)) { n["left_out_not_in_the_summary_table"]++; next }
          s = cs[id]; r = rv[id]
          st = (r == "practice_guideline") ? 4 : (r == "reviewed_by_expert_panel") ? 3 : (r == "criteria_provided,_multiple_submitters,_no_conflicts") ? 2 : 0
          if (!((s ~ /Pathogenic/ && st >= 2) || (s == "Likely_pathogenic" && st >= 3))) { n["left_out_not_confident_pathogenic"]++; next }
          k = $(col["written_out_as"])
          alt = (k == "DEL") ? "<DEL>" : (k == "DUP") ? "<DUP:TANDEM>" : (k == "INV") ? "<INV>" : "."
          hgvsc = $(col["hgvsc"]); if (hgvsc == "." || hgvsc == "") hgvsc = tx ":"
          nmd = ($(col["nmd"]) ~ /NMD_escaping_variant/) ? "NMD_escaping_variant" : ""
          print t[1], $(col["protein_position"]), h, $(col["consequence"]), nmd, $(col["symbol"]), hgvsc,
              $(col["chrom"]), $(col["pos"]), ".", alt, s, r, id, $(col["end"])
          first = $(col["consequence"]); sub(/&.*/, "", first)
          n["rows_written"]++; n["rows_written:" first]++ }
        END { for (k in n) print k "\t" n[k] > c }' "$W/class.tsv" "$W/wanted.txt" -
} | gzip > "$OUT"
if [[ -n $COUNTS ]]; then
    {
        printf 'count\tvalue\n'
        printf 'summary_records_grch38\t%s\n' "$(wc -l < "$W/class.tsv" | tr -d ' ')"
        if [[ -s $W/counts.tsv ]]; then sort "$W/counts.tsv"; fi
    } > "$COUNTS"
fi
