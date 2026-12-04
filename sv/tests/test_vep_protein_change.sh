#!/usr/bin/env bash
# Test of bin/vep_protein_change.sh with the stand-in VEP (tests/stand_in_vep;
# VEP itself runs on HGSC): written-out records reach VEP as they are; the
# exact symbolic deletion, tandem duplication and inversion reach it written
# out from the FASTA; an imprecise deletion, a symbolic insertion and a
# breakend are left out and counted; VEP's Ensembl transcript rows come out
# with the record's own position, RefSeq rows do not. Made-up sequence and
# records. Needs bcftools (with split-vep), samtools and bgzip on PATH.
set -euo pipefail
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
t=$(mktemp -d "${TMPDIR:-/tmp}/vep_protein_change_test_XXXXXX")
trap 'rm -rf "$t"' EXIT
mkdir -p "$t/bin" "$t/cache/homo_sapiens_merged/116_GRCh38" "$t/plugins"
ln -s "$repo/tests/stand_in_vep" "$t/bin/vep"
echo "1" > "$t/plugins/NMD.pm"
failed=0
fail() { echo "FAIL: $*" >&2; failed=1; }

# a made-up chromosome of 2,000 bases
awk 'BEGIN { p = "ACGTTGCAAGGCTTACCGATCGGATCCTAGCATGCATTAC"; s = ""; for (i = 0; i < 50; i++) s = s p
             print ">chrT"; print s }' > "$t/ref.fa"
samtools faidx "$t/ref.fa"
seq_of() { samtools faidx -n 0 "$t/ref.fa" "$1" | sed 1d; }
rc() { rev | tr ACGT TGCA; }
w1_ref=$(seq_of chrT:100-105); w2_ref=$(seq_of chrT:800-800)
{
    printf '##fileformat=VCFv4.2\n##contig=<ID=chrT,length=2000>\n'
    printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    printf '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n'
    printf '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise">\n'
    printf '##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="Interval">\n'
    printf '##INFO=<ID=CIEND,Number=2,Type=Integer,Description="Interval">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    printf 'chrT\t100\tw1\t%s\t%s\t.\tPASS\tSVTYPE=DEL;END=105\n' "$w1_ref" "${w1_ref:0:1}"
    printf 'chrT\t200\tdel1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=260\n'
    printf 'chrT\t300\tdup1\tN\t<DUP:TANDEM>\t.\tPASS\tSVTYPE=DUP;END=330\n'
    printf 'chrT\t400\tinv1\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=420;CIPOS=0,0;CIEND=0,0\n'
    printf 'chrT\t500\timp1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=600;IMPRECISE;CIPOS=-10,10\n'
    printf 'chrT\t600\tins1\tN\t<INS>\t.\tPASS\tSVTYPE=INS\n'
    printf 'chrT\t700\tbnd1\tA\tA[chrT:900[\t.\tPASS\tSVTYPE=BND\n'
    printf 'chrT\t800\tw2\t%s\t%sGGGCCC\t.\tPASS\tSVTYPE=INS\n' "$w2_ref" "$w2_ref"
} > "$t/in.vcf"
csq() { printf '%s|%s|MODERATE|%s|G|Transcript|%s|protein_coding|2/5||%s|%s|||%s|%s' "$@"; }
{
    printf 'w1\t%s,%s\n' "$(csq - inframe_deletion GENE1 ENST00000000001 ENST00000000001.3:c.10_14del \
        ENSP00000000001.2:p.Leu4_Ala5del 4-5/100 '')" "$(csq - inframe_deletion GENE1 NM_000001.1 \
        NM_000001.1:c.10_14del NP_000001.1:p.Leu4_Ala5del 4-5/100 '')"
    printf 'del1\t%s\n' "$(csq - frameshift_variant GENE1 ENST00000000001 ENST00000000001.3:c.20_79del \
        ENSP00000000001.2:p.Gly7AlafsTer3 7/100 NMD_escaping_variant)"
    printf 'dup1\t%s\n' "$(csq - inframe_insertion GENE2 ENST00000000002 ENST00000000002.1:c.5_34dup \
        ENSP00000000002.1:p.Ala2_Val11dup 2-11/50 '')"
    printf 'inv1\t%s\n' "$(csq - protein_altering_variant GENE2 ENST00000000002 ENST00000000002.1:c.40_59inv \
        ENSP00000000002.1:p.Arg20_Ser26delinsTrpLys 20-26/50 '')"
    printf 'w2\t%s\n' "$(csq - intron_variant GENE3 ENST00000000003 ENST00000000003.1:c.50+5_50+6insGGGCCC '' '' '')"
} > "$t/csq.tsv"

PATH="$t/bin:$PATH" STAND_IN_VEP_CSQ="$t/csq.tsv" STAND_IN_VEP_LOG="$t/vep_given.tsv" \
    STAND_IN_VEP_ARGS="$t/vep_args.txt" \
    bash "$repo/bin/vep_protein_change.sh" -i "$t/in.vcf" -f "$t/ref.fa" -c "$t/cache" -p "$t/plugins" \
    -t 2 -o "$t/out.tsv.gz" -k "$t/counts.tsv"

# VEP writes only the seven fields read (no GIVEN_REF or USED_REF, each a
# whole reference sequence per transcript entry)
fields=$(awk 'prev == "--fields" { print; exit } { prev = $0 }' "$t/vep_args.txt")
[[ $fields == "Consequence,Feature,HGVSc,HGVSp,Protein_position,SYMBOL,NMD" ]] || fail "VEP's --fields: '$fields'"

# what reached VEP
given() { awk -F'\t' -v id="$1" -v c="$2" '$1 == id { print $c }' "$t/vep_given.tsv"; }
[[ $(wc -l < "$t/vep_given.tsv" | tr -d ' ') == 5 ]] || fail "VEP got $(wc -l < "$t/vep_given.tsv") records, not 5"
[[ $(given w1 3) == "$w1_ref" && $(given w1 4) == "${w1_ref:0:1}" ]] || fail "w1 did not reach VEP as it is"
[[ $(given del1 2) == 200 && $(given del1 3) == "$(seq_of chrT:200-260)" ]] || fail "del1 REF"
[[ $(given del1 4) == "$(seq_of chrT:200-200)" ]] || fail "del1 ALT"
[[ $(given dup1 2) == 330 && $(given dup1 3) == "$(seq_of chrT:330-330)" ]] || fail "dup1 POS or REF"
[[ $(given dup1 4) == "$(seq_of chrT:330-330)$(seq_of chrT:301-330)" ]] || fail "dup1 ALT"
[[ $(given inv1 3) == "$(seq_of chrT:400-420)" ]] || fail "inv1 REF"
[[ $(given inv1 4) == "$(seq_of chrT:400-400)$(seq_of chrT:401-420 | rc)" ]] || fail "inv1 ALT"
for id in imp1 ins1 bnd1; do [[ -z $(given $id 1) ]] || fail "$id reached VEP"; done

# the rows: Ensembl transcripts only, the record's own position
expect=$(printf '%s\n' \
    "w1 ENST00000000001 ENSP00000000001.2:p.Leu4_Ala5del inframe_deletion 4-5/100 . 100 . written_out ." \
    "del1 ENST00000000001 ENSP00000000001.2:p.Gly7AlafsTer3 frameshift_variant 7/100 NMD_escaping_variant 200 260 symbolic DEL" \
    "dup1 ENST00000000002 ENSP00000000002.1:p.Ala2_Val11dup inframe_insertion 2-11/50 . 300 330 symbolic DUP" \
    "inv1 ENST00000000002 ENSP00000000002.1:p.Arg20_Ser26delinsTrpLys protein_altering_variant 20-26/50 . 400 420 symbolic INV" \
    "w2 ENST00000000003 . intron_variant . . 800 . written_out ." | sort)
got=$(gzip -dc "$t/out.tsv.gz" | awk -F'\t' 'NR > 1 { print $1, $2, $4, $5, $6, $8, $10, $11, $12, $13 }' | sort)
[[ $got == "$expect" ]] || fail "rows differ:"$'\n'"$got"$'\n'"expected:"$'\n'"$expect"
[[ $(gzip -dc "$t/out.tsv.gz" | sed -n 1p) == $'variant_id\ttranscript_id\thgvsc\thgvsp\tconsequence\tprotein_position\tsymbol\tnmd\tchrom\tpos\tend\tnotation\twritten_out_as' ]] \
    || fail "header"

# the counts
value() { awk -F'\t' -v k="$1" '$1 == k { print $2 }' "$t/counts.tsv"; }
for pair in records_written_out=2 records_symbolic=5 records_breakend_left_out=1 symbolic_written_out_DEL=1 \
    symbolic_written_out_DUP=1 symbolic_written_out_INV=1 symbolic_left_out_ends_not_exact_DEL=1 \
    symbolic_left_out_notation_INS=1 records_given_to_vep=5 vep_records_out=5 ensembl_transcript_rows=5 \
    rows_with_hgvsp=4 vep=116.3-stand-in vep_cache=homo_sapiens_merged/116_GRCh38; do
    [[ $(value "${pair%%=*}") == "${pair#*=}" ]] || fail "count ${pair%%=*}: $(value "${pair%%=*}"), not ${pair#*=}"
done

# -s: a record Nirvana already gives a protein change (w1) does not go to VEP
printf 'w1\n' > "$t/skip.txt"
PATH="$t/bin:$PATH" STAND_IN_VEP_CSQ="$t/csq.tsv" STAND_IN_VEP_LOG="$t/vep_given_s.tsv" \
    bash "$repo/bin/vep_protein_change.sh" -i "$t/in.vcf" -f "$t/ref.fa" -c "$t/cache" -p "$t/plugins" \
    -t 2 -s "$t/skip.txt" -o "$t/out_s.tsv.gz" -k "$t/counts_s.tsv"
[[ -z $(awk -F'\t' '$1 == "w1"' "$t/vep_given_s.tsv") ]] || fail "-s: w1 reached VEP"
[[ $(wc -l < "$t/vep_given_s.tsv" | tr -d ' ') == 4 ]] || fail "-s: VEP got $(wc -l < "$t/vep_given_s.tsv") records, not 4"
[[ -z $(gzip -dc "$t/out_s.tsv.gz" | awk -F'\t' '$1 == "w1"') ]] || fail "-s: a w1 row came out"
value_s() { awk -F'\t' -v k="$1" '$1 == k { print $2 }' "$t/counts_s.tsv"; }
for pair in records_left_to_nirvana=1 records_written_out=1 records_symbolic=5 records_given_to_vep=4 \
    vep_records_out=4 ensembl_transcript_rows=4 rows_with_hgvsp=3; do
    [[ $(value_s "${pair%%=*}") == "${pair#*=}" ]] || fail "-s count ${pair%%=*}: $(value_s "${pair%%=*}"), not ${pair#*=}"
done
if [[ $failed == 0 ]]; then
    echo "vep_protein_change: records, written-out sequences, rows, counts and -s as expected"
else
    exit 1
fi
