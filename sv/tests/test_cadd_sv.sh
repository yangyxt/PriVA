#!/usr/bin/env bash
# Made-up-data test of the two CADD-SV tasks (modules/cadd_sv.nf), run
# through tests/cadd_sv_test.nf: CADD_SV_INPUT (privasv cadd-sv-input) turns
# the records into CADD-SV intervals, CADD_SV runs CADD-SV on them. Fourteen
# made-up records (two made-up people) cover each rule that turns a record
# into an interval and each status; two records share one interval, one
# listed ID is not in the file, one record in the file is not listed, and
# one starts at a chromosome's first base (CADD-SV 2.0.4 cannot score it, so
# it must not be sent). By default a stand-in (tests/stand_in_caddsv)
# answers for caddsv, so the rules, the BED, the score table and the counts
# are checked anywhere. With --real it runs CADD-SV itself (HGSC) and checks
# that every interval sent got a PHRED. The match of each record to its PHRED
# and PP3/BP4 are tested by tests/test_acmg_criteria.py and privasv's unit
# tests. Needs nextflow and privasv on PATH.
# Run: bash tests/test_cadd_sv.sh NEW_WORK_DIR
#      bash tests/test_cadd_sv.sh NEW_WORK_DIR --real CADDSV_ENV ANNOTATIONS IMAGES CPUS
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
work=${1:?Supply a new work folder (outside Google Drive).}
shift
mode=stand_in
cpus=1
memory='2 GB'
if [[ ${1:-} == --real ]]; then
    mode=real
    env_dir=${2:?caddsv environment folder}
    annotations=${3:?CADD-SV annotation folder}
    images=${4:?Apptainer image folder}
    cpus=${5:-4}
    memory='16 GB'
fi
mkdir -p "$work"
cd "$work"
if [[ $mode == stand_in ]]; then
    env_dir=$work/stand_in_env
    annotations=$env_dir
    images=$env_dir
    mkdir -p "$env_dir/bin"
    cp "$repo/tests/stand_in_caddsv" "$env_dir/bin/caddsv"
    chmod +x "$env_dir/bin/caddsv"
fi

bases() {
    awk -v n="$1" -v b="${2:-ACGT}" 'BEGIN { s = ""; while (length(s) < n) s = s b; print substr(s, 1, n) }'
}
row() {
    printf '%s\t%s\t%s\t%s\t%s\t.\tPASS\t%s\tGT\t0/1\t./.\n' "$@"
}
{
    printf '##fileformat=VCFv4.2\n'
    for c in 1 2 3 4 5 6 7 8 9 X M; do printf '##contig=<ID=chr%s>\n' "$c"; done
    printf '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n'
    printf '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">\n'
    printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMADE_UP_A\tMADE_UP_B\n'
    row chr1 1000000 r01_del_30 "A$(bases 30)" A "SVTYPE=DEL;SVLEN=-30"
    row chr1 2000000 r02_del_200 "A$(bases 200)" A "SVTYPE=DEL;SVLEN=-200"
    row chr1 2000000 r03_del_200_same "A$(bases 200)" A "SVTYPE=DEL;SVLEN=-200"
    row chr2 2999999 r04_ins_60 T "T$(bases 60)" "SVTYPE=INS;SVLEN=60"
    row chr2 4000000 r05_ins_size_unknown G "G$(bases 40)NNNNN$(bases 40)" "SVTYPE=INS"
    row chr3 5000000 r06_delins "$(bases 120 ACGT)" "$(bases 20 CCGT)" "."
    row chr4 6000000 r07_dup_5000 N "<DUP:TANDEM>" "SVTYPE=DUP;END=6005000;SVLEN=5000"
    row chr5 7000000 r08_inv_2000 N "<INV>" "SVTYPE=INV;END=7002000;SVLEN=2000"
    row chr6 8000000 r09_bnd N "N]chr7:9000000]" "SVTYPE=BND"
    row chr7 1 r15_chrom_start "C$(bases 99 A)" G "SVTYPE=DEL;SVLEN=-99"
    row chrM 100 r10_chrM "A$(bases 60)" A "SVTYPE=DEL;SVLEN=-60"
    row chr8 9000000 r11_not_listed "A$(bases 80)" A "SVTYPE=DEL;SVLEN=-80"
    row chr9 10000000 r12_cnv N "<CNV>" "SVTYPE=CNV;END=10050000;SVLEN=50000"
    row chrX 11000000 r13_del_symbolic N "<DEL>" "SVTYPE=DEL;END=11010000;SVLEN=-10000"
} | gzip -n > Made_Up_Cohort.vcf.gz
printf '%s\n' r01_del_30 r02_del_200 r03_del_200_same r04_ins_60 r05_ins_size_unknown \
    r06_delins r07_dup_5000 r08_inv_2000 r09_bnd r10_chrM r12_cnv r13_del_symbolic \
    r14_not_in_file r15_chrom_start > Made_Up_Kept_IDs.txt

# Expected records table: ID, chrom, start, end, type, size, status
cat > want_records.tsv <<'EOF'
r01_del_30	chr1	1000000	1000030	DEL	30	not_scored_under_50_bases
r02_del_200	chr1	2000000	2000200	DEL	200	scored
r03_del_200_same	chr1	2000000	2000200	DEL	200	scored
r04_ins_60	chr2	2999999	3000000	INS	60	scored
r05_ins_size_unknown	chr2	4000000	4000001	INS	.	scored_insertion_size_unknown
r06_delins	chr3	4999999	5000119	DEL	100	scored
r07_dup_5000	chr4	6000000	6005000	DUP	5000	scored
r08_inv_2000	chr5	7000000	7002000	INV	2000	scored
r09_bnd	chr6	.	.	.	.	not_scored_breakend
r10_chrM	chrM	100	160	DEL	60	not_scored_chromosome
r12_cnv	chr9	10000000	10050000	CNV	50000	not_scored_type
r13_del_symbolic	chrX	11000000	11010000	DEL	10000	scored
r15_chrom_start	chr7	0	100	DEL	99	not_scored_chromosome_start
EOF
# Expected BED (one line per interval and type) with the stand-in's PHRED
cat > want_bed.tsv <<'EOF'
chr1	2000000	2000200	DEL	15
chr2	2999999	3000000	INS	5
chr2	4000000	4000001	INS	5
chr3	4999999	5000119	DEL	15
chr4	6000000	6005000	DUP	25
chr5	7000000	7002000	INV	25
chrX	11000000	11010000	DEL	25
EOF

nextflow -q run "$repo/tests/cadd_sv_test.nf" -c "$repo/tests/cadd_sv_test.config" \
    -work-dir "$work/work" --outdir "$work/results" \
    --cohort_vcf "$work/Made_Up_Cohort.vcf.gz" --kept_ids "$work/Made_Up_Kept_IDs.txt" \
    --cadd_sv_env "$env_dir" --cadd_sv_annotations "$annotations" --cadd_sv_images "$images" \
    --cadd_sv_cpus "$cpus" --cadd_sv_memory "$memory" --cadd_sv_time '3h'

fail=0
r=results/Made_Up_Cohort
header=$(head -1 "${r}_CADD_SV_Records.tsv")
want=$(printf 'variant_id\tchrom\tcadd_sv_start\tcadd_sv_end\tcadd_sv_type\tsize\tcadd_sv_status')
if [[ $header != "$want" ]]; then echo "FAIL records header: $header"; fail=1; fi
tail -n +2 "${r}_CADD_SV_Records.tsv" | sort > got_records.tsv
if ! diff <(sort want_records.tsv) got_records.tsv; then echo "FAIL records table"; fail=1; fi
if ! diff <(cut -f1-4 want_bed.tsv) "${r}_CADD_SV_Input.bed"; then echo "FAIL BED"; fail=1; fi
gzip -dc "${r}_CADD_SV_Scores.tsv.gz" > got_scores.tsv
phred=$(awk -F'\t' '$1 == "#chr" { for (i = 1; i <= NF; i++) if ($i == "CADD-SV_PHRED") print i }' got_scores.tsv)
if [[ -z $phred ]]; then echo "FAIL no CADD-SV_PHRED column"; fail=1; phred=5; fi
grep -v -e '^#' -e '^$' got_scores.tsv | cut -f1-4,"$phred" | sort > got_bed_phred.tsv
if [[ $mode == stand_in ]]; then
    if ! diff <(sort want_bed.tsv) got_bed_phred.tsv; then echo "FAIL scores"; fail=1; fi
else
    if ! diff <(cut -f1-4 want_bed.tsv | sort) <(cut -f1-4 got_bed_phred.tsv); then
        echo "FAIL intervals scored by CADD-SV"; fail=1
    fi
    bad=$(awk -F'\t' '$5 !~ /^[0-9.]+$/' got_bed_phred.tsv | wc -l)
    if [[ $bad -ne 0 ]]; then echo "FAIL $bad intervals without a PHRED"; fail=1; fi
    echo "== Made-up intervals scored by CADD-SV (chrom, start, end, type, PHRED)"
    cat got_bed_phred.tsv
fi
want_counts=$(printf '%s\n' 'records_listed	14' 'listed_ids_not_in_file	1' 'intervals_sent	7' \
    'status:not_scored_breakend	1' 'status:not_scored_chromosome	1' 'status:not_scored_type	1' \
    'status:not_scored_under_50_bases	1' 'status:not_scored_chromosome_start	1' 'status:scored	7' \
    'status:scored_insertion_size_unknown	1' 'scored_type:DEL	4' 'scored_type:DUP	1' 'scored_type:INS	2' \
    'scored_type:INV	1')
got_counts=$(grep -v '^item' "${r}_CADD_SV_Input_Counts.tsv")
if [[ $(sort <<< "$got_counts") != "$(sort <<< "$want_counts")" ]]; then
    echo "FAIL input counts:"; cat "${r}_CADD_SV_Input_Counts.tsv"; fail=1
fi
if [[ $(grep -E '^intervals_(sent|scored)' "${r}_CADD_SV_Counts.tsv" | cut -f2 | sort -u) != 7 ]]; then
    echo "FAIL CADD-SV counts:"; cat "${r}_CADD_SV_Counts.tsv"; fail=1
fi
grep caddsv_version "${r}_CADD_SV_Counts.tsv"
if [[ $fail -ne 0 ]]; then echo "test_cadd_sv ($mode): FAIL"; exit 1; fi
echo "test_cadd_sv ($mode): PASS"
