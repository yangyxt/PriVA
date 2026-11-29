#!/usr/bin/env bash
# vep_protein_change.sh: the protein change Ensembl VEP writes for each record
# and transcript, for PriVA's PS1 and PM5 rules (user, 29 November 2026: "THe
# mature tools features need to be reused as much as possible instead of
# inventing wheels from scratch, unless we have to", then "Check, then
# switch"). VEP runs with the options of PriVA's own ClinVar annotation that
# shape HGVSc, HGVSp and Protein_position (--merged --hgvs --use_transcript_ref
# --total_length) and with its NMD plugin, on the merged Ensembl and RefSeq
# cache of release -r only (default 116: PriVA's ClinVar index was annotated by
# VEP 116.3 with homo_sapiens_merged/116_GRCh38 and the GENCODE 50 FASTA), so
# that the SV records and the known ClinVar changes share one gene annotation
# (user, 29 November 2026: "you need the same version of gene annotation gtf
# used on both query records and known clinvar pathogenic records").
#
# Records: a written-out record goes to VEP as it is (INFO left out); a
# symbolic <DEL>, <DUP:TANDEM> or <INV> record with exact ends (no IMPRECISE
# flag; CIPOS and CIEND absent or 0,0) of at most -x bases is first written
# out from the FASTA: a deletion as its bases over the first base, a tandem
# duplication as its bases inserted after its end, an inversion as the first
# base and the reverse complement of the rest. Breakends and other notations
# are left out: no tool writes a protein change for them. With -s, the records
# listed there (one ID per line: those Nirvana already gives a protein change;
# user, 29 November 2026: "IF NirVanna already has the HGVSp for the query
# records, then we reuse it instead of launching VEP ourselves") do not go to
# VEP. All counted in -k.
#
# Output (-o, plain or .gz): variant_id, transcript_id, hgvsc, hgvsp,
# consequence, protein_position, symbol, nmd, chrom, pos, end, notation,
# written_out_as; one row per record and Ensembl transcript (Feature ENST),
# VEP's text as its VCF output writes it ('.' when empty). pos and end are the
# record's own (end '.' for a written-out record); notation is written_out or
# symbolic; written_out_as is DEL, DUP or INV for a symbolic record.
#
# Usage: vep_protein_change.sh -i IN.vcf[.gz] -f FASTA -c VEP_CACHE_DIR
#            -p VEP_PLUGIN_DIR -o OUT.tsv[.gz] [-r CACHE_RELEASE] [-t THREADS]
#            [-x MAX_BASES] [-s SKIP_IDS] [-k COUNTS.tsv]
# Needs vep, bcftools (with its split-vep plugin), samtools and bgzip on PATH.
set -euo pipefail

usage() { sed -n '2,37p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-2}"; }
IN="" FASTA="" CACHE="" PLUGINS="" OUT="" RELEASE=116 THREADS=1 CAP=5000000 SKIP="" COUNTS=""
while getopts "i:f:c:p:o:r:t:x:s:k:h" opt; do
    case $opt in
        i) IN=$OPTARG ;;
        f) FASTA=$OPTARG ;;
        c) CACHE=$OPTARG ;;
        p) PLUGINS=$OPTARG ;;
        o) OUT=$OPTARG ;;
        r) RELEASE=$OPTARG ;;
        t) THREADS=$OPTARG ;;
        x) CAP=$OPTARG ;;
        s) SKIP=$OPTARG ;;
        k) COUNTS=$OPTARG ;;
        h) usage 0 ;;
        *) usage ;;
    esac
done
[[ -n $IN && -n $FASTA && -n $CACHE && -n $PLUGINS && -n $OUT ]] || usage
for f in "$IN" "$FASTA" "$FASTA.fai"; do
    [[ -s $f ]] || { echo "vep_protein_change.sh: missing or empty: $f" >&2; exit 1; }
done
[[ -d $CACHE ]] || { echo "vep_protein_change.sh: no VEP cache folder: $CACHE" >&2; exit 1; }
[[ -s $PLUGINS/NMD.pm ]] || { echo "vep_protein_change.sh: no NMD plugin in $PLUGINS" >&2; exit 1; }
[[ $RELEASE =~ ^[0-9]+$ ]] || { echo "-r must be a cache release number: $RELEASE" >&2; exit 2; }
[[ -d $CACHE/homo_sapiens_merged/${RELEASE}_GRCh38 ]] \
    || { echo "vep_protein_change.sh: no merged cache ${RELEASE}_GRCh38 in $CACHE/homo_sapiens_merged" >&2; exit 1; }
[[ $THREADS =~ ^[0-9]+$ && $THREADS -ge 1 ]] || { echo "-t must be a number: $THREADS" >&2; exit 2; }
[[ $CAP =~ ^[0-9]+$ ]] || { echo "-x must be a number of bases: $CAP" >&2; exit 2; }
if [[ -n $SKIP && ! -f $SKIP ]]; then echo "vep_protein_change.sh: no ID list $SKIP" >&2; exit 1; fi
for t in vep bcftools samtools bgzip; do
    command -v "$t" > /dev/null || { echo "vep_protein_change.sh: $t is not on PATH" >&2; exit 1; }
done

W=$(mktemp -d "${TMPDIR:-.}/vep_protein_change_XXXXXX")
trap 'rm -rf "$W"' EXIT
mkdir -p "$W/sort"
count() { printf "%s\t%s\n" "$1" "$2" >> "$W/counts.tsv"; }

# 1. the records by notation: written-out ones as they are (INFO, QUAL and
#    FILTER left out), symbolic ones to be written out, breakends left out
: > "$W/split.tsv"
bcftools view -G "$IN" | awk -F'\t' -v OFS='\t' -v w="$W/written.vcf" -v s="$W/symbolic.vcf" -v c="$W/split.tsv" \
    -v skip="${SKIP:-/dev/null}" '
    BEGIN { while ((getline id < skip) > 0) if (id != "") left[id] = 1 }
    /^##/ { print > w; print > s; next }
    /^#/ { print > w; print > s; next }
    ($3 in left) { m["left_to_nirvana"]++; next }
    { if ($5 ~ /^</) { print > s; k = "symbolic" }
      else if (index($5, "[") || index($5, "]")) k = "breakend_left_out"
      else { $6 = "."; $7 = "."; $8 = "."; print > w; k = "written_out" }
      m[k]++ }
    END { for (k in m) print k "\t" m[k] > c }'
while IFS=$'\t' read -r k v; do count "records_$k" "$v"; done < "$W/split.tsv"

# 2. the symbolic records with exact ends written out from the FASTA
fmt='%CHROM\t%POS\t%ID\t%ALT\t%INFO/END'
hdr=$(grep '^##INFO' "$W/symbolic.vcf" || true)
for tag in IMPRECISE CIPOS CIEND; do
    if grep -q "^##INFO=<ID=$tag," <<< "$hdr"; then fmt="$fmt\t%INFO/$tag"; else fmt="$fmt\t."; fi
done
: > "$W/sel.tsv"
if grep -q -v '^#' "$W/symbolic.vcf"; then
    bcftools query -f "$fmt\n" "$W/symbolic.vcf" | awk -F'\t' -v OFS='\t' -v cap="$CAP" -v sel="$W/sel.tsv" '
        { kind = ($4 == "<DEL>") ? "DEL" : ($4 == "<DUP:TANDEM>") ? "DUP" : ($4 == "<INV>") ? "INV" : ""
          if (kind == "") { m["symbolic_left_out_notation_" substr($4, 2, length($4) - 2)]++; next }
          exact = ($6 != "1") && ($7 == "." || $7 == "0,0") && ($8 == "." || $8 == "0,0")
          if (!exact) { m["symbolic_left_out_ends_not_exact_" kind]++; next }
          len = $5 - $2
          if (len < 1) { m["symbolic_left_out_end_not_after_pos_" kind]++; next }
          if (len > cap) { m["symbolic_left_out_longer_than_cap_" kind]++; next }
          m["symbolic_written_out_" kind]++
          print $1, $2, $3, kind, $5 > sel }
        END { for (k in m) print k "\t" m[k] }' > "$W/sel_counts.tsv"
    while IFS=$'\t' read -r k v; do count "$k" "$v"; done < "$W/sel_counts.tsv"
fi
{
    printf '##fileformat=VCFv4.2\n'
    printf '##INFO=<ID=WO_KIND,Number=1,Type=String,Description="Symbolic record written out: DEL, DUP (tandem) or INV">\n'
    printf '##INFO=<ID=WO_POS,Number=1,Type=Integer,Description="POS of the symbolic record">\n'
    printf '##INFO=<ID=WO_END,Number=1,Type=Integer,Description="END of the symbolic record">\n'
    awk -F'\t' '{ printf "##contig=<ID=%s,length=%s>\n", $1, $2 }' "$FASTA.fai"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    if [[ -s $W/sel.tsv ]]; then
        awk -F'\t' '{ print $1 ":" $2 "-" $5 }' "$W/sel.tsv" | sort -u > "$W/full.txt"
        awk -F'\t' '$4 == "INV" { print $1 ":" ($2 + 1) "-" $5 }' "$W/sel.tsv" | sort -u > "$W/inner.txt"
        # one line per sequence: name, then the bases
        samtools faidx -n 0 -r "$W/full.txt" "$FASTA" | awk '/^>/ { name = substr($0, 2); next } { print name "\t" $0 }' > "$W/full.tsv"
        : > "$W/inner.tsv"
        if [[ -s $W/inner.txt ]]; then
            samtools faidx -n 0 -i -r "$W/inner.txt" "$FASTA" \
                | awk '/^>/ { name = substr($0, 2); sub(/\/rc$/, "", name); next } { print name "\t" $0 }' > "$W/inner.tsv"
        fi
        awk -F'\t' -v OFS='\t' -v c="$W/miss.tsv" '
            FILENAME == ARGV[1] { full[$1] = toupper($2); next }
            FILENAME == ARGV[2] { inner[$1] = toupper($2); next }
            { s = full[$1 ":" $2 "-" $5]
              if (s == "") { miss++; next }
              info = "WO_KIND=" $4 ";WO_POS=" $2 ";WO_END=" $5
              if ($4 == "DEL") print $1, $2, $3, s, substr(s, 1, 1), ".", ".", info
              else if ($4 == "DUP") { b = substr(s, length(s), 1); print $1, $5, $3, b, b substr(s, 2), ".", ".", info }
              else { r = inner[$1 ":" ($2 + 1) "-" $5]
                     if (r == "") { miss++; next }
                     print $1, $2, $3, s, substr(s, 1, 1) r, ".", ".", info } }
            END { print "symbolic_left_out_no_sequence\t" (miss + 0) > c }' "$W/full.tsv" "$W/inner.tsv" "$W/sel.tsv"
    fi
} | bgzip > "$W/symbolic_written.vcf.gz"
if [[ -s $W/miss.tsv ]]; then
    while IFS=$'\t' read -r k v; do
        if [[ $v -gt 0 ]]; then count "$k" "$v"; fi
    done < "$W/miss.tsv"
fi

# 3. one file for VEP, in order
bgzip -c "$W/written.vcf" > "$W/written.vcf.gz"
bcftools concat -Oz -o "$W/both.vcf.gz" "$W/written.vcf.gz" "$W/symbolic_written.vcf.gz" 2> "$W/concat.log" \
    || { cat "$W/concat.log" >&2; exit 1; }
bcftools sort -T "$W/sort/" -Oz -o "$W/vep_in.vcf.gz" "$W/both.vcf.gz" 2> "$W/sort.log" \
    || { cat "$W/sort.log" >&2; exit 1; }
records=$(bcftools view -H "$W/vep_in.vcf.gz" | wc -l | tr -d ' ')
count records_given_to_vep "$records"

# 4. VEP and one row per record and Ensembl transcript
printf 'variant_id\ttranscript_id\thgvsc\thgvsp\tconsequence\tprotein_position\tsymbol\tnmd\tchrom\tpos\tend\tnotation\twritten_out_as\n' > "$W/out.tsv"
if [[ $records -gt 0 ]]; then
    fork=()
    [[ $THREADS -gt 1 ]] && fork=(--fork "$THREADS")
    # only the seven fields read below: with --use_transcript_ref (which VEP
    # also turns on by itself for this cache) every transcript entry would
    # carry GIVEN_REF and USED_REF, each the record's whole reference sequence
    # (35 GB for 2,917 large ClinVar records, HGSC job 1568619); the values
    # read are the same (job 1568629: every column of 100,043 rows of 2,057
    # ClinVar records; the 60,575 HGVSp rows equal PriVA's index)
    FIELDS=Consequence,Feature,HGVSc,HGVSp,Protein_position,SYMBOL,NMD
    vep --input_file "$W/vep_in.vcf.gz" --output_file "$W/vep_out.vcf" --format vcf --vcf \
        --species homo_sapiens --assembly GRCh38 --cache --offline --merged --dir_cache "$CACHE" \
        --cache_version "$RELEASE" \
        --fasta "$FASTA" --hgvs --use_transcript_ref --numbers --symbol --canonical --total_length \
        --variant_class --fields "$FIELDS" --dir_plugins "$PLUGINS" --plugin NMD ${fork[@]+"${fork[@]}"} \
        --buffer_size 1000 --no_stats --warning_file "$W/vep_warnings.txt" --force_overwrite
    count vep_warning_lines "$(cat "$W/vep_warnings.txt" 2> /dev/null | wc -l | tr -d ' ')"
    bgzip -f "$W/vep_out.vcf"
    count vep_records_out "$(bcftools view -H "$W/vep_out.vcf.gz" | wc -l | tr -d ' ')"
    bcftools +split-vep -d \
        -f '%ID\t%Feature\t%HGVSc\t%HGVSp\t%Consequence\t%Protein_position\t%SYMBOL\t%NMD\t%CHROM\t%POS\t%INFO/WO_POS\t%INFO/WO_END\t%INFO/WO_KIND\n' \
        "$W/vep_out.vcf.gz" \
        | awk -F'\t' -v OFS='\t' -v c="$W/row_counts.tsv" '
            $2 ~ /^ENST/ {
                for (i = 1; i <= 13; i++) if ($i == "") $i = "."
                sym = ($13 != ".")
                print $1, $2, $3, $4, $5, $6, $7, $8, $9, sym ? $11 : $10, sym ? $12 : ".",
                    sym ? "symbolic" : "written_out", $13
                rows++; if ($4 != ".") p++ }
            END { print "ensembl_transcript_rows\t" (rows + 0) > c; print "rows_with_hgvsp\t" (p + 0) > c }' >> "$W/out.tsv"
    while IFS=$'\t' read -r k v; do count "$k" "$v"; done < "$W/row_counts.tsv"
fi
case $OUT in
    *.gz) gzip -c "$W/out.tsv" > "$OUT" ;;
    *) cp "$W/out.tsv" "$OUT" ;;
esac
if [[ -n $COUNTS ]]; then
    {
        printf 'count\tvalue\n'
        printf 'vep\t%s\n' "$(vep --help 2> /dev/null | awk '/ensembl-vep/ { print $NF; exit }')"
        printf 'vep_cache\thomo_sapiens_merged/%s_GRCh38\n' "$RELEASE"
        if [[ -s $W/counts.tsv ]]; then
            awk -F'\t' '{ s[$1] += $2 } END { for (k in s) print k "\t" s[k] }' "$W/counts.tsv" | sort
        fi
    } > "$COUNTS"
fi
