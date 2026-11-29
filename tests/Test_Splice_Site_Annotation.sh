#!/usr/bin/env bash
# Made-up records (a breakend, a deletion, an inversion, a written-out
# deletion away from every site, an insertion) against a made-up splice-site
# map of two genes; the table must match the hand-worked expected one.
# Needs bcftools and bedtools on PATH. Run: bash tests/Test_Splice_Site_Annotation.sh
set -euo pipefail
repo="$(cd "$(dirname "$0")/.." && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
gzip -c "$repo/tests/Splice_Site_Test_Sites.bed" > "$tmp/sites.bed.gz"
bash "$repo/bin/splice_site_annotation.sh" -v "$repo/tests/Splice_Site_Test_Records.vcf" \
    -s "$tmp/sites.bed.gz" -w 100 -o "$tmp/out.tsv"
diff "$repo/tests/Expected_Splice_Site_Annotation.tsv" "$tmp/out.tsv"
echo "splice-site annotation test passed"
