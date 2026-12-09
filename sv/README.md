# Structural variants (sv/)

This folder holds the structural-variant part of PriVA. It reads
structural-variant (SV), copy-number (CNV) and tandem-repeat (TR) records,
annotates them, matches ACMG criteria following PriVA's rules, and ranks them
per family. For now it runs on its own, with its own `main.nf`,
`nextflow.config` and Rust programs. Run every command below from this folder.

## Contents

| Item | What it is |
| --- | --- |
| `main.nf` | One Nextflow pipeline. `--action` picks a single step or a cohort workflow. |
| `nextflow.config` | Settings and defaults, each with a comment. |
| `modules/` | The Nextflow tasks. |
| `bin/` | Two shell helpers for VEP protein changes. |
| `Cargo.toml` | The Cargo workspace of the two Rust programs: one `Cargo.lock`, one `target/` folder. |
| `privasv/` | Rust program `privasv`, one subcommand per task: filters, concept columns, ACMG criteria, class and ranking. Its gene-condition hub (each row's inheritance and penetrance) is PriVA's own code, called through PriVA's library in `../rust`. |
| `history_matcher/` | Rust program `history_matcher`. It matches records against ClinVar and DGAP history, by effect and by allele. |
| `tests/` | Made-up inputs and the test runner. |
| `Environment.yml` | Conda environment for the tasks: Nextflow, mawk, and Python with pyBigWig (for the tests only). |

## Requirements

- Nextflow 26.10 and mawk (`Environment.yml`).
- `privasv` and `history_matcher`, built with cargo (below) and on PATH. privasv needs PriVA's `rust/` folder next to `sv/`, as in a full PriVA checkout; PriVA's library needs Rust 1.90 or later.
- PriVA's program `priva` on PATH, for the steps that read PriVA's caches.
- For the cohort workflows: bcftools (CNV workflow), an AnnotSV environment
  (SV and CNV workflows), and optionally nmd_projector and a STIX container
  (SV workflow).

## Build

```bash
cargo build --release --workspace
```

This builds both programs into `target/release`; put that folder on PATH.

## Cohort workflows

Every cohort workflow takes a pedigree table with six tab-separated columns:
family, person, father, mother, sex (1 male, 2 female) and affected
(1 unaffected, 2 affected). A 0 marks a parent who was not sequenced. Each
workflow checks that the samples of its VCF are exactly the people of the
pedigree table.

SV records. Each VCF needs Nirvana's JSON of the same name
(`<stem>.vcf.gz` beside `<stem>.json.gz`, block-compressed as Nirvana writes
it):

```bash
nextflow run main.nf --action sv_workflow --ped PED \
    --sv_vcf 'COHORT_SV_*.vcf.gz' --nirvana_json 'COHORT_SV_*.json.gz' \
    --annotation Homo_sapiens.GRCh38.115.gtf.gz \
    --annotsv_env ANNOTSV_ENV --annotsv_user_files GNOMAD_SV_FILES \
    --nmd_env NMD_ENV --nmd_repo NMD_PROJECTOR_CHECKOUT \
    --reference_fasta GRCh38.fa --cache_bundle CACHE_BUNDLE --outdir OUT_SV
```

Without `--nmd_repo`, the workflow ends after the STIX filter. STIX is asked
only when `--stix_sets` or `--stix_index` is given (see `nextflow.config` for
the STIX settings).

CNV records:

```bash
nextflow run main.nf --action cnv_workflow --ped PED \
    --cnv_vcf 'COHORT_CNV_*.vcf.gz' \
    --annotation Homo_sapiens.GRCh38.115.gtf.gz \
    --annotsv_env ANNOTSV_ENV --annotsv_user_files GNOMAD_SV_FILES \
    --gene_gate Gene_Gate.tsv.gz --outdir OUT_CNV
```

TR records. The input is one merged cohort repeat VCF, with one record per
locus and the `REPCN` format field:

```bash
nextflow run main.nf --action tr_workflow --ped PED \
    --tr_vcf COHORT_REPEATS.vcf.gz \
    --strchive_json STRchive-loci.json --outdir OUT_TR
```

## Cache bundle

`--cache_bundle` names one folder that holds every cache the annotation tasks
reuse. A cache's own parameter wins over the bundle's copy.

| File in the bundle | Its own parameter | Made by |
| --- | --- | --- |
| `Ensembl_Domain_Spans.tsv.gz` | `--domain_spans` | `--action build_domain_spans` |
| `PriVA_Intolerant_Domains.txt.gz` | `--intolerant_list` | `--action export_intolerant_list` |
| `Domain_Function_Judgement.tsv.gz` | `--domain_judgement` | `--action judge_domain_function` |
| `Gene_Gate.tsv.gz` | `--gene_gate` | `--action build_gene_gate` |
| `PriVA_ClinVar_Exon_AF.tsv.gz` | `--exon_af` | `--action export_clinvar_caches` |
| `ucsc.hg38.fasta.repeat.bed.gz` | `--repeats` | PriVA's `data/repeats` |
| `hpo_condition_mechanism_cache.json.gz` | `--gene_inheritance_cache` | PriVA's `data/patho_mechanism` |
| `hgnc_non_alt_loci_set_sha256_890b18743cc8.tsv` | `--hgnc_table` | PriVA's `data/hgnc` |
| `gene_dosage_sensitivity.hg19.tsv` | `--clingen_dosage` | PriVA's `data/clingen` |
| `loeuf_dataset.tsv.gz` | `--loeuf_table` | PriVA's `data/loeuf` |
| `pext/exp_prop_mean.bw`, `pext/tissues/*.bw` | `--pext_mean`, `--pext_tissues` | PriVA's pext cache |
| `dispensable_gene_list.txt` | `--dispensable_genes` | PriVA's `data/dispensable_genes` |

## Single steps

Each step of the workflows also runs alone with `--action NAME`. The
parameters a step needs are named in `main.nf`; a missing one stops the run
with its name.

- Reading and annotation: `nirvana_reader`, `annotsv`, `build_gnomad_sv_files`,
  `domain_lookup`, `expression_lookup`, `join_concepts`, `keep_rows`.
- Caches: `build_domain_spans`, `export_intolerant_list`, `export_pm1_regions`,
  `judge_domain_function`, `export_clinvar_caches`, `build_gene_gate`,
  `build_protein_change_cache`.
- Pathogenic history: `build_effect_cache`, `build_large_clinvar_vcf`,
  `build_projected_effect_cache`, `match_effect`, `build_allele_cache`,
  `match_allele`.
- Criteria and class: `acmg_criteria`, `sv_class`.
- STIX: `stix_index`, `stix_check`.

## Tests

```bash
bash tests/Run_Tests.sh
```

The runner needs nextflow, python3 with pyBigWig, and `privasv` and
`history_matcher` on PATH (or cargo, to build them). It runs the Rust unit
tests, the single steps and the cohort workflows on made-up inputs. The CNV
workflow and STIX tests need bcftools, and are skipped without it.
