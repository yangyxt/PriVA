#!/usr/bin/env bash
# The splice sites of every isoform against each record of a VCF.
#
# Site map: one BED line per splice site (Splice_Sites_GRCh38.bed.gz, made from
# GENCODE's transcripts, RefSeq and CHESS merged with IsoMatch; columns in its
# cache README). A site's position is the intron base next to the exon; its two
# canonical bases are that base and the next one into the intron.
#
# For each record:
#   affected sites  - sites whose two canonical bases the record changes: the
#                     bases a deletion removes, an inversion reverses or a
#                     duplication copies, the two bases beside an insertion
#                     point, the base of a breakend
#   nearby sites    - sites within -w bases outside those bases, unaffected,
#                     with their distance in bases
# Each site is written as position:kind:genes:labels:transcripts, where labels
# say whether a GENCODE basic, a MANE Select or an Ensembl decay-labelled
# transcript uses it.
#
# Needs bcftools and bedtools on PATH.
# Usage: splice_site_annotation.sh -v records.vcf.gz -s sites.bed.gz [-w 1000] -o out.tsv
set -euo pipefail
usage() { echo "usage: $0 -v records.vcf.gz -s sites.bed.gz [-w 1000] -o out.tsv" >&2; exit 2; }
window=1000
vcf= sites= out=
while getopts 'v:s:w:o:' opt; do
    case $opt in
        v) vcf=$OPTARG ;;
        s) sites=$OPTARG ;;
        w) window=$OPTARG ;;
        o) out=$OPTARG ;;
        *) usage ;;
    esac
done
[ -n "$vcf" ] && [ -n "$sites" ] && [ -n "$out" ] || usage
tmp=$(mktemp -d "${TMPDIR:-/tmp}/splice_sites.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

# 1. Each record as the bases it changes (BED: 0-based start, end), keyed by
#    chromosome, start and ID so that records stay apart even without an ID.
bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/SVTYPE\t%INFO/END\n' "$vcf" \
  | awk -F'\t' -v OFS='\t' '
    { chrom = $1; pos = $2 + 0; id = $3; ref = $4; alt = $5; t = $6; end = $7
      sym = (alt ~ /^</)
      if (t == "." || t == "")
          t = (length(ref) > length(alt) ? "DEL" : (length(alt) > length(ref) ? "INS" : "SUB"))
      if (t == "BND" || index(alt, "[") || index(alt, "]")) { a = pos; b = pos; t = "BND" }
      else if (t == "INS")                               { a = pos; b = pos + 1 }
      else if (sym && end != "." && end != "")           { a = pos + 1; b = end + 0 }
      else if (t == "DUP" && length(alt) > length(ref))  { a = pos + 1; b = pos + length(alt) - length(ref) }
      else if (length(ref) > 1)                          { a = pos + 1; b = pos + length(ref) - 1 }
      else                                               { a = pos; b = pos }
      if (b < a) b = a
      print chrom, a - 1, b, id, t }' \
  | LC_ALL=C sort -k1,1 -k2,2n > "$tmp/records.bed"

# 2. Each site as its two canonical bases.
gzip -dc "$sites" | awk -F'\t' -v OFS='\t' '
    /^#/ { next }
    { p = $3 + 0
      if (($4 == "donor" && $6 == "+") || ($4 == "acceptor" && $6 == "-")) { s = p; e = p + 1 }
      else { s = p - 1; e = p }
      print $1, s - 1, e, $1 ":" p ":" $4, $5, $6, $7, $9, $10 }' > "$tmp/motifs.bed"

# 3. Affected: the two bases overlap the changed bases. Nearby: within the window.
bedtools intersect -a "$tmp/records.bed" -b "$tmp/motifs.bed" -wa -wb > "$tmp/affected.tsv"
bedtools window -a "$tmp/records.bed" -b "$tmp/motifs.bed" -w "$window" > "$tmp/window.tsv"

# 4. One row per record, in the order of the VCF's sorted records.
awk -F'\t' -v OFS='\t' '
    function item(   tx, lab) { tx = $13; gsub(/\|[^,]*/, "", tx); lab = ($14 == "-" ? "" : $14)
                                return $9 ":" $12 ":" lab ":" tx }
    FILENAME == ARGV[1] { k = $1 ":" $2 ":" $4; order[++n] = k; rec[k] = $4 OFS $1 OFS ($2 + 1) OFS $3 OFS $5; next }
    { k = $1 ":" $2 ":" $4; site = k SUBSEP $9 }
    FILENAME == ARGV[2] { if (site in hit) next; hit[site] = 1
                          aff[k] = aff[k] (aff[k] == "" ? "" : ";") item(); naff[k]++
                          tx = $13; gsub(/\|[^,]*/, "", tx); m = split(tx, T, ",")
                          for (i = 1; i <= m; i++) if (!((k SUBSEP T[i]) in lost)) {
                              lost[k SUBSEP T[i]] = 1; los[k] = los[k] (los[k] == "" ? "" : ",") T[i] }
                          next }
    FILENAME == ARGV[3] { if ((site in hit) || (site in near_seen)) next; near_seen[site] = 1
                          split($9, P, ":"); p = P[2] + 0; a = $2 + 1; b = $3 + 0
                          d = (p < a ? a - p : p - b)
                          near[k] = near[k] (near[k] == "" ? "" : ";") item() ":" d "b"; nnear[k]++; next }
    END { print "ID", "CHROM", "START", "END", "SVTYPE", "affected_site_count", "transcripts_with_an_affected_site",
                "affected_sites", "nearby_unaffected_site_count", "nearby_unaffected_sites"
          for (i = 1; i <= n; i++) { k = order[i]
              print rec[k], naff[k] + 0, (los[k] == "" ? "-" : los[k]), (aff[k] == "" ? "-" : aff[k]),
                    nnear[k] + 0, (near[k] == "" ? "-" : near[k]) } }
' "$tmp/records.bed" "$tmp/affected.tsv" "$tmp/window.tsv" > "$out"
