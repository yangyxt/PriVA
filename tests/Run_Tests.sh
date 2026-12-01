#!/usr/bin/env bash
# Runs the unit tests, then the actions and the cohort workflows
# (sv_workflow and tr_workflow; cnv_workflow where bcftools is on PATH)
# through Nextflow on
# the made-up inputs. Needs nextflow, python3 (with pyBigWig; it only makes
# the made-up inputs and checks the outputs), and history_matcher and
# privasv (or cargo, to build them) on PATH. A stand-in answers for
# PriVA's program priva.
# Run: bash tests/Run_Tests.sh
set -euo pipefail
repo="$(cd "$(dirname "$0")/.." && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

if ! command -v privasv >/dev/null; then
    cargo build --release --manifest-path "$repo/privasv/Cargo.toml" \
        --target-dir "$tmp/cargo_judge"
    export PATH="$tmp/cargo_judge/release:$PATH"
fi
if command -v cargo >/dev/null; then
    cargo test -q --release --manifest-path "$repo/privasv/Cargo.toml" \
        --target-dir "$tmp/cargo_judge"
else
    echo "note: cargo not on PATH, Rust unit tests skipped"
fi

python3 -B "$repo/tests/test_domain_tasks.py"

python3 -B "$repo/tests/test_domain_tasks.py" \
    --write-fixture "$tmp/fixture"
# the stand-in for PriVA's program
export PATH="$tmp/fixture/stand_in_bin:$PATH"
cd "$tmp"
nf() {
    nextflow -q run "$repo/main.nf" -work-dir "$tmp/work" \
        --outdir "$tmp/out" "$@"
}
nf --action build_domain_spans --ensembl_release test \
    --ensembl_core_url "file://$tmp/fixture/core_tables"
nf --action export_intolerant_list \
    --intolerant_cache "$tmp/fixture/intolerant.rkyv"
nf --action judge_domain_function \
    --domain_spans "$tmp/out/Ensembl_test_Domain_Spans.tsv.gz" \
    --priva_interpro_dir "$tmp/fixture/interpro"
nf --action domain_lookup \
    --domain_judgement "$tmp/out/Domain_Function_Judgement.tsv.gz" \
    --nmd_table "$tmp/fixture/Test_NMD.tsv" \
    --domain_spans "$tmp/out/Ensembl_test_Domain_Spans.tsv.gz" \
    --intolerant_list "$tmp/out/PriVA_Intolerant_Domains.txt.gz"
diff "$tmp/fixture/expected_lookup.tsv" \
    "$tmp/out/Test_NMD_Domain_Lookup.tsv"
python3 -B "$repo/tests/test_expression_lookup.py"
python3 -B "$repo/tests/test_expression_lookup.py" \
    --write-fixture "$tmp/expression"
nf --action expression_lookup \
    --nmd_table "$tmp/expression/Test_Rows.tsv" \
    --annotation "$tmp/expression/Test.gtf" \
    --pext_mean "$tmp/expression/mean.bw" \
    --pext_tissues "$tmp/expression/tissues/*.bw"
diff "$tmp/expression/expected_expression.tsv" \
    "$tmp/out/Test_Rows_Expression_Lookup.tsv"
python3 -B "$repo/tests/test_nirvana_reader.py"
python3 -B "$repo/tests/test_nirvana_reader.py" \
    --write-fixture "$tmp/nirvana"
nf --action nirvana_reader \
    --nirvana_json "$tmp/nirvana/Made_Up.json.gz" \
    --annotation "$tmp/nirvana/Made_Up.gtf"
diff "$tmp/nirvana/expected_rows.tsv" \
    <(gzip -dc "$tmp/out/Made_Up_Nirvana_Rows.tsv.gz")
diff "$tmp/nirvana/expected_records.tsv" \
    <(gzip -dc "$tmp/out/Made_Up_Nirvana_Records.tsv.gz")
python3 -B "$repo/tests/test_join_concepts.py"
python3 -B "$repo/tests/test_join_concepts.py" \
    --write-fixture "$tmp/join"
nf --action join_concepts \
    --nmd_table "$tmp/join/Join_Test.tsv" \
    --nirvana_rows "$tmp/join/Join_Test_Nirvana_Rows.tsv.gz" \
    --domain_lookup_table "$tmp/join/Join_Test_Domain_Lookup.tsv" \
    --expression_lookup_table \
        "$tmp/join/Join_Test_Expression_Lookup.tsv" \
    --protein_change_table "$tmp/join/Join_Test_VEP_Protein_Change.tsv"
diff "$tmp/join/expected_concepts.tsv" \
    "$tmp/out/Join_Test_Concepts.tsv"
python3 -B "$repo/tests/test_gene_gate.py"
python3 -B "$repo/tests/test_gene_gate.py" --write-fixture "$tmp/gate"
nf --action export_clinvar_caches --clinvar_export_memory '1 GB' \
    --clinvar_exon_af_cache "$tmp/gate/exons.rkyv" \
    --clinvar_aa_cache "$tmp/gate/aa.rkyv" \
    --clinvar_splice_cache "$tmp/gate/splice.rkyv"
nf --action build_gene_gate --annotation "$tmp/gate/Gate.gtf" \
    --clinvar_transcripts \
        "$tmp/out/PriVA_ClinVar_Pathogenic_Transcripts.tsv" \
    --priva_data_dir "$tmp/gate/data"
test "$(awk -F'\t' '$NF == "yes"' "$tmp/out/Gene_Gate.tsv" | wc -l)" -eq 5

python3 -B "$repo/tests/test_acmg_criteria.py"
python3 -B "$repo/tests/test_acmg_criteria.py" \
    --write-fixture "$tmp/criteria"
privasv acmg-criteria \
    --concepts "$tmp/criteria/Made_Up_Concepts.tsv" \
    --gene-gate "$tmp/criteria/gate.tsv" \
    --exon-af "$tmp/criteria/exon_af.tsv.gz" \
    --repeats "$tmp/criteria/repeats.bed.gz" \
    --out "$tmp/criteria/direct.tsv" --counts "$tmp/criteria/direct.counts"
nf --action acmg_criteria \
    --concepts "$tmp/criteria/Made_Up_Concepts.tsv" \
    --gene_gate "$tmp/criteria/gate.tsv" \
    --exon_af "$tmp/criteria/exon_af.tsv.gz" \
    --repeats "$tmp/criteria/repeats.bed.gz"
diff "$tmp/criteria/direct.tsv" \
    "$tmp/out/Made_Up_Concepts_ACMG_Criteria.tsv"
# PS1 and PM5 (29 November 2026): the task with the known changes gives what
# privasv gives directly
python3 -B "$repo/tests/test_acmg_criteria.py" \
    --write-known-fixture "$tmp/known"
privasv acmg-criteria --concepts "$tmp/known/Made_Up_Known_Concepts.tsv" \
    --gene-gate "$tmp/known/gate.tsv" \
    --exon-af "$tmp/known/exon_af.tsv.gz" \
    --repeats "$tmp/known/repeats.bed.gz" \
    --known-changes "small=$tmp/known/small.tsv.gz" \
    "large=$tmp/known/large.tsv.gz" \
    --out "$tmp/known/direct.tsv" --counts "$tmp/known/direct.counts"
nf --action acmg_criteria \
    --concepts "$tmp/known/Made_Up_Known_Concepts.tsv" \
    --gene_gate "$tmp/known/gate.tsv" \
    --exon_af "$tmp/known/exon_af.tsv.gz" \
    --repeats "$tmp/known/repeats.bed.gz" \
    --known_changes "$tmp/known/small.tsv.gz,$tmp/known/large.tsv.gz"
diff "$tmp/known/direct.tsv" \
    "$tmp/out/Made_Up_Known_Concepts_ACMG_Criteria.tsv"
# PP3 and BP4 (29 November 2026): the task with CADD-SV's tables gives what
# privasv gives directly; then the two CADD-SV tasks with the stand-in caddsv
python3 -B "$repo/tests/test_acmg_criteria.py" \
    --write-cadd-fixture "$tmp/cadd"
privasv acmg-criteria --concepts "$tmp/cadd/Made_Up_Concepts.tsv" \
    --gene-gate "$tmp/cadd/gate.tsv" \
    --exon-af "$tmp/cadd/exon_af.tsv.gz" \
    --repeats "$tmp/cadd/repeats.bed.gz" \
    --cadd-sv-records "$tmp/cadd/cadd_sv_records.tsv" \
    --cadd-sv-scores "$tmp/cadd/cadd_sv_scores.tsv.gz" \
    --out "$tmp/cadd/direct.tsv" --counts "$tmp/cadd/direct.counts"
nf --action acmg_criteria \
    --concepts "$tmp/cadd/Made_Up_Concepts.tsv" \
    --gene_gate "$tmp/cadd/gate.tsv" \
    --exon_af "$tmp/cadd/exon_af.tsv.gz" \
    --repeats "$tmp/cadd/repeats.bed.gz" \
    --cadd_sv_records "$tmp/cadd/cadd_sv_records.tsv" \
    --cadd_sv_scores "$tmp/cadd/cadd_sv_scores.tsv.gz"
diff "$tmp/cadd/direct.tsv" \
    "$tmp/out/Made_Up_Concepts_ACMG_Criteria.tsv"
bash "$repo/tests/test_cadd_sv.sh" "$tmp/cadd_sv_tasks"
if ! command -v history_matcher >/dev/null; then
    cargo build --release --manifest-path "$repo/history_matcher/Cargo.toml" \
        --target-dir "$tmp/cargo"
    export PATH="$tmp/cargo/release:$PATH"
fi
if command -v cargo >/dev/null; then
    cargo test -q --manifest-path "$repo/history_matcher/Cargo.toml" \
        --target-dir "$tmp/cargo"
else
    echo "note: cargo not on PATH, Rust unit tests skipped"
fi
python3 -B "$repo/tests/test_history_matcher.py" \
    --write-fixture "$tmp/history"
nf --action build_effect_cache --history_release Test \
    --clinvar_vep_vcfs "$tmp/history/ClinVar_VEP.vcf"
nf --action build_allele_cache --history_release Test \
    --clinvar_summary "$tmp/history/variant_summary.txt.gz" \
    --dgap_gvf "$tmp/history/dgap.gvf.gz" \
    --clinvar_submissions "$tmp/history/submission_summary.txt"
nf --action build_large_clinvar_vcf --history_release Test \
    --clinvar_summary "$tmp/history/variant_summary.txt.gz" \
    --clinvar_vcf "$tmp/history/clinvar.vcf" \
    --reference_fasta "$tmp/history/reference.fa"
nf --action build_projected_effect_cache --history_release Test \
    --projected_tables "$tmp/history/ClinVar_Large_NMD_Projector.tsv" \
    --allele_cache "$tmp/out/History_Allele_Cache_Test.tsv.gz"
# PS1 and PM5: the large ClinVar records through VEP (here the stand-in,
# tests/stand_in_vep; VEP itself runs on HGSC)
bash "$repo/tests/test_vep_protein_change.sh"
nf --action build_protein_change_cache --history_release Test \
    --large_clinvar_vcf "$tmp/history/ClinVar_Large_Records_Reviewed.vcf" \
    --clinvar_summary "$tmp/history/variant_summary_reviewed.txt.gz" \
    --vep_fasta "$tmp/history/reference.fa" --vep_env "$tmp/history/vep_env" \
    --vep_cache "$tmp/history/vep_cache" --vep_plugins "$tmp/history/vep_plugins" \
    --vep_cpus 1 --vep_memory '1 GB'
nf --action match_effect --concepts "$tmp/history/Made_Up_Concepts.tsv" \
    --effect_cache "$tmp/out/History_*Effect_Cache_Test.tsv.gz"
nf --action match_allele \
    --nirvana_records "$tmp/history/Made_Up_Nirvana_Records.tsv" \
    --allele_cache "$tmp/out/History_Allele_Cache_Test.tsv.gz"
python3 -B "$repo/tests/test_history_matcher.py" --check "$tmp/out"
python3 -B "$repo/tests/test_annotsv.py"
python3 -B "$repo/tests/test_annotsv.py" --write-fixture "$tmp/annotsv"
nf --action build_gnomad_sv_files \
    --gnomad_sv_bed "$tmp/annotsv/gnomad_sites.bed" \
    --gnomad_sv_header "$tmp/annotsv/gnomad_sites.header.tsv" \
    --gnomad_sv_memory '1 GB'
nf --action annotsv \
    --nirvana_records "$tmp/annotsv/Made_Up_Nirvana_Records.tsv" \
    --annotsv_env "$tmp/annotsv/annotsv_env" --annotsv_memory '1 GB' \
    --annotsv_user_files "$tmp/out/gnomAD_SV_User_Files"
python3 -B "$repo/tests/test_annotsv.py" --check "$tmp/out"
echo "PASS: unit tests and Nextflow run"
python3 -B "$repo/tests/test_cohort_workflows.py" --write-fixture "$tmp/cohort"
nf --action sv_workflow --ped "$tmp/cohort/Made_Up_Cohort.ped" \
    --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --criteria_table "$tmp/cohort/Made_Up_Criteria.tsv" \
    --gene_inheritance_cache "$tmp/cohort/Made_Up_Condition_Cache.json.gz" \
    --hgnc_table "$tmp/cohort/Made_Up_HGNC.tsv" --clingen_dosage "$tmp/cohort/Made_Up_ClinGen.tsv" \
    --loeuf_table "$tmp/cohort/Made_Up_LOEUF.tsv" \
    --judge_memory '1 GB'
python3 -B "$repo/tests/test_cohort_workflows.py" --check-sv "$tmp/out"
nf --action sv_workflow --filter_a_source annotation \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --criteria_table "$tmp/cohort/Made_Up_Criteria.tsv" \
    --gene_inheritance_cache "$tmp/cohort/Made_Up_Condition_Cache.json.gz" \
    --hgnc_table "$tmp/cohort/Made_Up_HGNC.tsv" --clingen_dosage "$tmp/cohort/Made_Up_ClinGen.tsv" \
    --loeuf_table "$tmp/cohort/Made_Up_LOEUF.tsv" \
    --judge_memory '1 GB'
python3 -B "$repo/tests/test_cohort_workflows.py" --check-sv-annotation "$tmp/out"
nf --action keep_rows --keep_rows_table "$tmp/cohort/Made_Up_Criteria.tsv" \
    --keep_rows_ids "$tmp/out/Made_Up_SV_Frequency_Kept_IDs.txt" \
    --judge_memory '1 GB'
test "$(tail -n +2 "$tmp/out/Made_Up_Criteria_Kept.tsv" | cut -f1 | sort | tr '\n' ' ')" = "SV1 SV8 "
# the same from a gzip table; an empty ID list keeps the header line only
gzip -c "$tmp/cohort/Made_Up_Criteria.tsv" > "$tmp/cohort/Made_Up_Criteria_Gz.tsv.gz"
nf --action keep_rows --keep_rows_table "$tmp/cohort/Made_Up_Criteria_Gz.tsv.gz" \
    --keep_rows_ids "$tmp/out/Made_Up_SV_Frequency_Kept_IDs.txt" \
    --judge_memory '1 GB'
cmp "$tmp/out/Made_Up_Criteria_Kept.tsv" "$tmp/out/Made_Up_Criteria_Gz_Kept.tsv"
cp "$tmp/cohort/Made_Up_Criteria.tsv" "$tmp/cohort/Made_Up_Criteria_None.tsv"
: > "$tmp/cohort/no_ids.txt"
nf --action keep_rows --keep_rows_table "$tmp/cohort/Made_Up_Criteria_None.tsv" \
    --keep_rows_ids "$tmp/cohort/no_ids.txt" --judge_memory '1 GB'
cmp <(head -1 "$tmp/cohort/Made_Up_Criteria.tsv") "$tmp/out/Made_Up_Criteria_None_Kept.tsv"
nf --action sv_class --sv_class_stem Made_Up_SV_Again \
    --family_evidence "$tmp/out/Made_Up_SV_Family_Evidence.tsv.gz" \
    --frequency_table "$tmp/out/Made_Up_SV_Frequency.tsv.gz" \
    --frequency_ids "$tmp/out/Made_Up_SV_Frequency_Kept_IDs.txt" \
    --criteria_table "$tmp/out/Made_Up_Criteria_Kept.tsv" \
    --gene_inheritance_cache "$tmp/cohort/Made_Up_Condition_Cache.json.gz" \
    --hgnc_table "$tmp/cohort/Made_Up_HGNC.tsv" --clingen_dosage "$tmp/cohort/Made_Up_ClinGen.tsv" \
    --loeuf_table "$tmp/cohort/Made_Up_LOEUF.tsv" \
    --judge_memory '1 GB'
cmp "$tmp/out/Made_Up_SV_SV_Class.tsv" "$tmp/out/Made_Up_SV_Again_SV_Class.tsv"
PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action sv_workflow \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --criteria_table "$tmp/cohort/Made_Up_Criteria.tsv" \
    --gene_inheritance_cache "$tmp/cohort/Made_Up_Condition_Cache.json.gz" \
    --hgnc_table "$tmp/cohort/Made_Up_HGNC.tsv" --clingen_dosage "$tmp/cohort/Made_Up_ClinGen.tsv" \
    --loeuf_table "$tmp/cohort/Made_Up_LOEUF.tsv" \
    --stix_index "$tmp/cohort/stix_index" \
    --stix_database "$tmp/cohort/stix_samples.ped.db" --judge_memory '1 GB' \
    --stix_jobs 2 --stix_memory '1 GB'
python3 -B "$repo/tests/test_cohort_workflows.py" --check-sv-stix "$tmp/out"
PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action sv_workflow \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --criteria_table "$tmp/cohort/Made_Up_Criteria.tsv" \
    --gene_inheritance_cache "$tmp/cohort/Made_Up_Condition_Cache.json.gz" \
    --hgnc_table "$tmp/cohort/Made_Up_HGNC.tsv" --clingen_dosage "$tmp/cohort/Made_Up_ClinGen.tsv" \
    --loeuf_table "$tmp/cohort/Made_Up_LOEUF.tsv" \
    --stix_index "$tmp/cohort/stix_index" --stix_min_reads 5 \
    --stix_database "$tmp/cohort/stix_samples.ped.db" --judge_memory '1 GB' \
    --stix_jobs 2 --stix_memory '1 GB'
python3 -B "$repo/tests/test_cohort_workflows.py" --check-sv-stix-reads "$tmp/out"
# a long-read sample set in two parts beside the stand-in STIX: the parts
# are joined, a person with two samples counts once, the set only reports
PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action sv_workflow \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --criteria_table "$tmp/cohort/Made_Up_Criteria.tsv" \
    --gene_inheritance_cache "$tmp/cohort/Made_Up_Condition_Cache.json.gz" \
    --hgnc_table "$tmp/cohort/Made_Up_HGNC.tsv" --clingen_dosage "$tmp/cohort/Made_Up_ClinGen.tsv" \
    --loeuf_table "$tmp/cohort/Made_Up_LOEUF.tsv" \
    --stix_index "$tmp/cohort/stix_index" \
    --stix_database "$tmp/cohort/stix_samples.ped.db" \
    --stix_sets "$tmp/cohort/stix_sets.tsv" --stix_copy_index_to "$tmp" \
    --judge_memory '1 GB' --stix_jobs 2 --stix_memory '1 GB'
python3 -B "$repo/tests/test_cohort_workflows.py" --check-sv-stix-sets "$tmp/out"
# the private copy of the read-only part is gone
if ls -d "$tmp"/stix_index_copy_* > /dev/null 2>&1; then
    echo "a private copy of a STIX index was left behind" >&2
    exit 1
fi
# a STIX set with the role filter drops above 5% as an allele frequency;
# STIX is asked only about the records the population filter kept
sed 's/\treport\t/\tfilter\t/' "$tmp/cohort/stix_sets.tsv" \
    > "$tmp/cohort/stix_sets_filter.tsv"
PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action sv_workflow \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --stix_sets "$tmp/cohort/stix_sets_filter.tsv" --stix_copy_index_to "$tmp" \
    --frequency_test value \
    --judge_memory '1 GB' --stix_jobs 2 --stix_memory '1 GB'
python3 -B "$repo/tests/test_cohort_workflows.py" --check-sv-stix-set-filters "$tmp/out"
# the same with the binomial test (the default): 10 of 98 people is within
# chance at the limit, so the record stays; with the criteria table the
# class step reads STIX for PM2, BA1, BS1 and BS2 (privasv 0.27.0)
PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action sv_workflow \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --criteria_table "$tmp/cohort/Made_Up_Criteria.tsv" \
    --stix_sets "$tmp/cohort/stix_sets_filter.tsv" --stix_copy_index_to "$tmp" \
    --judge_memory '1 GB' --stix_jobs 2 --stix_memory '1 GB'
python3 -B "$repo/tests/test_cohort_workflows.py" --check-sv-stix-binomial "$tmp/out"
# the same compared as a share of people, with a limit above 10 of 98
PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action sv_workflow \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --stix_sets "$tmp/cohort/stix_sets_filter.tsv" --stix_copy_index_to "$tmp" \
    --stix_frequency_unit people --max_stix_frequency 0.11 \
    --frequency_test value \
    --judge_memory '1 GB' --stix_jobs 2 --stix_memory '1 GB'
python3 -B "$repo/tests/test_cohort_workflows.py" --check-sv-stix-people "$tmp/out"
# the limit's old name stops the run instead of being ignored
if nf --action sv_workflow --ped "$tmp/cohort/Made_Up_Cohort.ped" \
    --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --max_stix_share 0.01 > "$tmp/cohort/old_name.txt" 2>&1; then
    echo "sv_workflow accepted the old name max_stix_share" >&2
    exit 1
fi
grep -q "max_stix_frequency" "$tmp/cohort/old_name.txt"
# a people table that lacks one sample of the set stops the step
grep -v '^Q.lr' "$tmp/cohort/long_people.tsv" > "$tmp/cohort/long_people_short.tsv"
sed "s#$tmp/cohort/long_people.tsv#$tmp/cohort/long_people_short.tsv#" \
    "$tmp/cohort/stix_sets.tsv" > "$tmp/cohort/stix_sets_short.tsv"
if PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action sv_workflow \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --stix_sets "$tmp/cohort/stix_sets_short.tsv" \
    --stix_copy_index_to "$tmp" --judge_memory '1 GB' --stix_jobs 2 \
    --stix_memory '1 GB' > "$tmp/cohort/short_people.txt" 2>&1; then
    echo "the frequency step accepted a people table that lacks a sample" >&2
    exit 1
fi
grep -q "the people table lists 99" "$tmp/cohort/short_people.txt"
# a sets table that lists a part twice is refused
{ cat "$tmp/cohort/stix_sets.tsv"; tail -n 1 "$tmp/cohort/stix_sets.tsv"; } \
    > "$tmp/cohort/stix_sets_twice.tsv"
if PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action sv_workflow \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" --sv_vcf "$tmp/cohort/Made_Up_SV.vcf" \
    --nirvana_json "$tmp/cohort/Made_Up_SV.json.gz" \
    --annotation "$tmp/cohort/Made_Up.gtf" \
    --population_table "$tmp/cohort/Made_Up_Population.tsv" \
    --stix_sets "$tmp/cohort/stix_sets_twice.tsv" \
    --stix_copy_index_to "$tmp" > "$tmp/cohort/twice_sets.txt" 2>&1; then
    echo "sv_workflow accepted a sets table that lists a part twice" >&2
    exit 1
fi
grep -q "listed twice" "$tmp/cohort/twice_sets.txt"
nf --action tr_workflow --ped "$tmp/cohort/Made_Up_Cohort.ped" \
    --tr_vcf "$tmp/cohort/Made_Up_TR_Cohort.vcf.gz" \
    --strchive_json "$tmp/cohort/Made_Up_STRchive_Loci.json"
python3 -B "$repo/tests/test_cohort_workflows.py" --check-tr "$tmp/out"
# a merged repeat VCF with two records for one locus is refused
gzip -dc "$tmp/cohort/Made_Up_TR_Cohort.vcf.gz" > "$tmp/cohort/Made_Up_TR_Once.vcf"
{ cat "$tmp/cohort/Made_Up_TR_Once.vcf"
  grep -m 1 -v '^#' "$tmp/cohort/Made_Up_TR_Once.vcf"
} > "$tmp/cohort/Made_Up_TR_Twice.vcf"
if privasv tr-class --vcf "$tmp/cohort/Made_Up_TR_Twice.vcf" \
    --ped "$tmp/cohort/Made_Up_Cohort.ped" \
    --strchive "$tmp/out/STRchive_Loci.tsv" --out "$tmp/cohort/twice_class.tsv" \
    --out-loci "$tmp/cohort/twice_loci.tsv" \
    --counts "$tmp/cohort/twice_counts.tsv" 2> "$tmp/cohort/twice_error.txt"; then
    echo "tr-class accepted two records for one locus" >&2
    exit 1
fi
grep -q "one record per locus" "$tmp/cohort/twice_error.txt"
if command -v bcftools >/dev/null; then
    nf --action cnv_workflow --ped "$tmp/cohort/Made_Up_Cohort.ped" \
        --cnv_vcf "$tmp/cohort/Made_Up_CNV_*.vcf.gz" \
        --annotation "$tmp/cohort/Made_Up.gtf" \
        --annotsv_env "$tmp/annotsv/annotsv_env" --annotsv_memory '1 GB' \
        --judge_memory '1 GB'
    python3 -B "$repo/tests/test_cohort_workflows.py" --check-cnv "$tmp/out"
    # with the long-read sample set: columns added, the classes the same
    PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action cnv_workflow \
        --ped "$tmp/cohort/Made_Up_Cohort.ped" \
        --cnv_vcf "$tmp/cohort/Made_Up_CNV_*.vcf.gz" \
        --annotation "$tmp/cohort/Made_Up.gtf" \
        --annotsv_env "$tmp/annotsv/annotsv_env" --annotsv_memory '1 GB' \
        --stix_sets "$tmp/cohort/stix_sets.tsv" --stix_copy_index_to "$tmp" \
        --judge_memory '1 GB' --stix_jobs 2 --stix_memory '1 GB'
    python3 -B "$repo/tests/test_cohort_workflows.py" --check-cnv "$tmp/out"
    python3 -B "$repo/tests/test_cohort_workflows.py" --check-cnv-stix-sets "$tmp/out"
    PATH="$tmp/cohort/stand_in_bin:$PATH" nf --action stix_check \
        --stix_truth_vcf "$tmp/cohort/stix_truth.vcf" \
        --stix_samples "$tmp/cohort/stix_truth_samples.tsv" \
        --stix_truth_stem Made_Up_Truth --stix_index "$tmp/cohort/stix_index" \
        --stix_database "$tmp/cohort/stix_samples.ped.db" --judge_memory '1 GB' \
        --stix_jobs 2 --stix_memory '1 GB'
    python3 -B "$repo/tests/test_cohort_workflows.py" --check-stix-truth "$tmp/out"
else
    echo "note: bcftools not on PATH, cnv_workflow and stix_check tests skipped"
fi
# The splice sites of every isoform: the step and its hand-worked test moved
# into nmd_projector 0.8.0 (its tests/Run_Tests.sh) on 28 November 2026.
