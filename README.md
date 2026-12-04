# PriVA-nextflow

PriVA-nextflow runs PriVA as a Nextflow workflow over one cohort VCF. It validates and annotates the cohort once, then filters and prioritizes every pedigree family in its own tasks; without a pedigree, one run covers all samples without family filtering. PriVA's own steps run in the `priva` program (Rust); VEP and CADD run as their authors ship them. It produces family-filtered variants, ACMG evidence and transcript-level rankings for SNVs and short indels. It is not a structural-variant/CNV workflow.

```mermaid
flowchart LR
    I[Cohort VCF] --> V[Validate inputs and resources]
    P[Pedigree, optional + configuration] --> V
    V --> A[Annotate the cohort once: VEP, CADD]
    A --> F1[Filter family 1]
    A --> F2[Filter family 2 ...]
    F1 --> R1[ACMG + ranking, family 1]
    F2 --> R2[ACMG + ranking, family 2 ...]
    R1 --> O[Variants + ranked tables + provenance]
    R2 --> O
```

**One entry point.** A run starts from the cohort VCF and annotates it one task per annotation step (VEP, CADD and the other steps). It was qualified against the earlier Snakemake workflow, which this workflow replaces: on a trio, and on the same three samples as three families and without a pedigree, the annotated VCF, the CADD table and every family's outputs were identical, with the local executor and with the Slurm profile. To avoid annotating the same variants again, use the annotation hub (`--annotation_hub`); to finish an interrupted run, use `-resume`. The earlier annotated mode, which imported a ready VCF/CADD pair, was removed. SpliceAI v1 and prepared SpliceAI2 caches each use their own splicing and ACMG cutoffs ([spliceai_cutoffs.py](scripts/spliceai_cutoffs.py)); SpliceAI2 uses its authors' recommended thresholds (0.1, 0.25 and 0.5 in place of SpliceAI v1's 0.2, 0.5 and 0.8). Installation, stub execution and successful scheduling do not establish family or scientific-profile qualification.

**Structural variants.** The folder [sv/](sv/README.md) holds the pipeline for structural-variant, copy-number and tandem-repeat records. For now it runs on its own, with its own `main.nf`; see [sv/README.md](sv/README.md).

## Install

Use Linux x86-64, Bash, standard GNU tools, network access and Micromamba, Mamba or Conda. Begin in this checkout; the commands below move to an external run directory before launching Nextflow. Keep source, input and storage paths free of spaces or shell metacharacters. Genome-wide resource acquisition and cache building need suitable disk, memory and batch resources.

The tree below shows the default storage locations and how each resource is prepared. Blue path names and tokens follow the YAML configuration; the labels distinguish downloads, builds, manual inputs, bundled snapshots and package exports. Bundled data stay in the checkout; fresh CADD environments use the existing Mamba root. The Nextflow driver and JRE have their own cache-root entry.

[![PriVA-nextflow installation tree showing bundled data, separate Mamba environments, configurable cache paths, the Nextflow driver and scratch space, with resource preparation labels.](docs/installation_layout.svg)](docs/installation_layout.svg)

[Open the full-size SVG](docs/installation_layout.svg). Supplied originals are preserved; managed copies and converted outputs use the configured cache folders. Explicit reference/mapping paths and completed legacy software retain their selected locations.

```bash
PRIVA_ROOT="$(pwd)"
cp "$PRIVA_ROOT/config.yaml" ../priva-nextflow.local.yaml
PRIVA_CONFIG="$(realpath ../priva-nextflow.local.yaml)"
```

Edit the copy before installation:

| Setting | Required choice |
|---|---|
| `cache_root` | Existing, writable, dedicated absolute resource directory outside the checkout |
| `tmp_dir` | Existing, writable absolute temporary-work directory outside the checkout |
| `assembly` | `hg19`/`GRCh37` or `hg38`/`GRCh38` |
| `vep_installed_version` | Numeric VEP major, for example `"116"`; match software, plugins and caches |
| `ref_genome` | Optional existing assembly-correct indexed FASTA; empty selects managed acquisition |
| `primateai_prescore` | Completed publisher PrimateAI file for the selected assembly |
| `spliceai_snv_prescore`, `spliceai_indel_prescore` | Completed publisher files appropriate to the selected assembly/profile |

Obtain restricted publisher files under their own registration and license terms, and set their paths before installing; the installation does not prompt for them.

The installation runs as one Nextflow task per install step, listed in [`conf/install_steps.json`](conf/install_steps.json). Four commands set it up and start it, each the tool's own. Use the `vep_installed_version` of your configuration in the first line (`116` here):

```mermaid
flowchart LR
    E["1 mamba env create<br/>priva_acmg, VEP 116"] --> N["2 bootstrap_nextflow_runtime.sh<br/>pinned driver and JRE"]
    N --> P["3 bootstrap_priva_rust.py<br/>the priva program"]
    P --> I["4 nextflow run main.nf --action install<br/>preflight, then one task per step"]
```

```bash
# 1. The scientific environment, with the VEP release of vep_installed_version
sed 's/^  - ensembl-vep$/  - ensembl-vep=116.*/' "$PRIVA_ROOT/acmg_conda_rough.yml" > ../priva_acmg.yml
mamba env create --name priva_acmg --file ../priva_acmg.yml
mamba activate priva_acmg

# 2. The pinned Nextflow driver and its private JRE
PRIVA_CACHE="$(yq -r '.cache_root' "$PRIVA_CONFIG")"
bash "$PRIVA_ROOT/scripts/bootstrap_nextflow_runtime.sh" install \
  --prefix "$PRIVA_CACHE/runtime/priva-nextflow-25.10.4"
PRIVA_NF="$PRIVA_CACHE/runtime/priva-nextflow-25.10.4/bin/nextflow"

# 3. The priva program, built in the active environment
PRIVA_BINARY="$(python "$PRIVA_ROOT/scripts/bootstrap_priva_rust.py" install \
  --source-root "$PRIVA_ROOT" --cache-root "$PRIVA_CACHE" |
  python -c 'import json, sys; print(json.load(sys.stdin)["binary"])')"

# 4. Every install step as its own task, launched outside the checkout
mkdir -p "$PRIVA_ROOT/../priva-install" && cd "$PRIVA_ROOT/../priva-install"
"$PRIVA_NF" run "$PRIVA_ROOT/main.nf" --action install \
  --install_config "$PRIVA_CONFIG" --resource_root "$PRIVA_CACHE/resources" \
  --priva_binary "$PRIVA_BINARY" --install_outdir "$PRIVA_CACHE/published"
```

Before any step, a preflight task checks the files you supply for the steps that will run (the SpliceAI and PrimateAI publisher files must be set, as absolute paths to completed files) and the data files shipped in the checkout, so a missing file stops the run before any download. The installed configuration is `published/config.yaml`, with `priva_binary` and the ClinVar PM5 index (`clinvar_pm5_index`) set; use it as `PRIVA_CONFIG` in the sections below. The installation does not export the installed environments; [export them](#exporting-the-installed-environments) afterwards when you need those files. No family input is required at this stage. Run the same command again to reuse the steps already built.

The shell installer that preceded this route (`scripts/install_utils.sh main_install`) was removed; commit 841e200 is the last tree that has it.

Each step writes only into `resource_root/STEP/LINEAGE/data`. Its lineage is a hash of the step's code, the settings that change its results, the files you supply, the current release of a changing source (ClinVar, InterPro, ClinGen, VEP plugins and others) and the content of every step it needs (a hash of that step's result files). A step whose folder already holds `receipt.json` is reused, so a later run builds only what changed, and a step below it only when its inputs' files changed. Finished folders are read-only. The last task writes one configuration and `resources.lock.json`, which names every step's lineage and output keys. `--adopt_config OLD.yaml --adopt all --run_steps ID,ID` takes every other step's files from an existing installation without copying them. SpliceVault, MaveDB, UTRannotator and LOFTEE keep the release they were first built from (recorded in `resource_root/pins.json`) until you ask for a newer one with `--refresh B5,B6,B1,B8`. The ClinVar download (step D0) keeps its release for three calendar months, the original installer's refresh interval, then takes the current one; `--refresh D0` takes it sooner. gnomAD downloads run as 24 tasks, one per chromosome.

The Rust workflow reads checked `.rkyv` caches using the existing configuration keys. InterPro and assembly-specific ClinGen archives are bundled. The larger ClinVar gene archive is generated during installation from the bundled pickle under `cache_root`, along with conversions of the other prepared caches. Original pickles remain available to the cache builders. Installation publishes native paths after conversion succeeds and reuses completed conversions on later runs; changing the storage format does not require repeating VEP annotation. See [cache formats and installation](rust/CACHE_FORMATS.md#6-distribution-and-installation).

Building `priva` also needs `pkg-config`, a C compiler, and the static development
libraries for Expat >=2.6.0 and libyaml >=0.2.5 (`expat` and `yaml` in Conda;
`libexpat1-dev` and `libyaml-dev` on Debian or Ubuntu). The installer discovers the active Python environment's package metadata
and records the selected library version and SHA256 in the build profile. Expat
and libyaml are linked into the executable, so running `priva` needs no separate
XML or YAML library. Redistributions must retain the [Expat](rust/src/EXPAT_LICENSE),
[libyaml](rust/src/LIBYAML_LICENSE), [PyYAML](rust/src/PYYAML_LICENSE), and
[CPython](rust/src/PYTHON_LICENSE) notices with the program.

To rebuild only the InterPro member-signature mapping from an already acquired,
version-pinned XML file, use the optional procedure:

```bash
"$PRIVA_BINARY" interpro-mapping build \
  --xml /path/to/interpro.xml.gz --output /path/to/interpro.mapping.rkyv
```

It preserves duplicate member entries, GO terms, source text handling and nested
element clearing, using Expat and the CPython 3.12 codec fallback profile. The
archive publishes atomically after complete readback; failure retains the prior
output. This procedure does not download data or replace the installer's separate
VCF-format inventory/report workflow. Custom Python-registered codecs are outside
the standalone source profile. Qualify a new XML/parser profile before adopting it.

For the matching official VEP116 UTRAnnotator module, the installer deploys
deterministic reporting of all calculated UTR effects and retains the original
module and patch. The biological calculations are unchanged; other VEP releases
are left unchanged. See [`data/vep`](data/vep/README.md).

CADD scores come from upstream `CADD.sh` (CADD-scripts v1.7.2) with all of CADD's own data. Install step E1 installs it the original way, each file downloaded only when missing with its MD5 checked once, then replaces two of its scripts with PriVA's faster copies in [`scripts/cadd_scripts`](scripts/cadd_scripts/README.md): the prescore lookup starts from a position index built once beside each prescored table, and MMSplice reloads a saved exon table. Both write the same output as upstream. `CADD.sh` runs as a child process whose Snakemake builds its own environments under `cadd_base_dir/envs/conda`; its Snakemake needs a `conda` program (24.7.1 or later) on `PATH`. The standalone `cadd.nf` runs the same `CADD.sh` on one VCF and writes its CADD table:

Fresh `priva_acmg` environments include Conda. For existing environments, step
E1 checks `PATH`, `CONDA_EXE`, then `cadd_parent_dir/conda_frontend`.
If none supplies compatible Conda, it uses the selected Micromamba/Mamba/Conda
to create that separate tool-only frontend with Conda 24.9.2 from conda-forge.
Existing scientific environments and their package exports remain unchanged.
CADD callers discover the same frontend without replacing the active Python.
Step E1 prepares this prerequisite before it installs CADD. An incomplete
frontend is retained and reported; it is never overwritten or mistaken for a
ready one.

```bash
nextflow run "$PRIVA_ROOT/cadd.nf" -c "$PRIVA_ROOT/conf/cadd.config" \
  --input "$(realpath inputs/cohort.vcf.gz)" --assembly GRCh38 \
  --cadd_base_dir "$PRIVA_CACHE/CADD/CADD-scripts-1.7.2" --outdir "$(realpath cadd_out)"
```

### Exporting the installed environments

`priva installed-environment` exports the packages actually installed, including version/build pins and pip dependencies, to `cache_root/priva_acmg.installed.yml` and, for each environment `CADD.sh` built, `cache_root/cadd-*.installed.yml`. These portable YAML files omit host prefixes and environment variables:

```bash
"$PRIVA_BINARY" installed-environment export --config "$PRIVA_CONFIG" \
  --manager micromamba --name priva_acmg
"$PRIVA_BINARY" installed-environment export-installation --config "$PRIVA_CONFIG" \
  --manager micromamba
```

Use `export --prefix /absolute/completed/prefix --name portable_name` for an
explicit prefix. A byte-identical existing export is reused read-only. A linked
export additionally needs stable, committed local git-annex content; a changed
or foreign linked destination is retained and refused. Ordinary matching-schema
exports can be atomically refreshed. These commands do not activate, solve, or
install environments.


Small HGNC snapshots and assembly/release-specific transcript mappings remain bundled under [`data/hgnc`](data/hgnc/README.md). Default installation selects the mapping for the configured assembly and VEP major; explicitly supplied mappings stay selected. Different versions have distinct filenames.

Activate `priva_acmg` using the chosen environment manager. Set these shell variables to your existing cache directory and a durable directory for run products:

```bash
PRIVA_CACHE="$(yq -r '.cache_root' "$PRIVA_CONFIG")"
mkdir -p "$PRIVA_ROOT/../priva-runs/nextflow"
PRIVA_RUNS="$(realpath "$PRIVA_ROOT/../priva-runs/nextflow")"
PRIVA_NF="$PRIVA_CACHE/runtime/priva-nextflow-25.10.4/bin/nextflow"
cd "$PRIVA_RUNS"
"$PRIVA_NF" run "$PRIVA_ROOT/main.nf" --help
```

The cache path is read from the installed configuration. Keep this external launch directory so `.nextflow` state, logs and run products stay outside the checkout. The driver is separate from the scientific environment.

## Prepare the inputs

- Supply the cohort as one BGZF `*.vcf.gz` with its adjacent `.tbi`.
- Retain the full cohort VCF and pedigree. Every PED family is filtered and prioritized in its own tasks; `--family ID` runs only that family. Without `--ped`, one run covers all samples with allele-frequency filtering only, as the earlier shell workflow did. Every PED sample must occur in the VCF, sample identifiers must be unique, and family/sample names must be safe file-name tokens.
- Use a tab-delimited PED with at least the standard six columns: family, individual, father, mother, sex, phenotype. Put the affected proband first within each family. Sex is `0` unknown, `1` male or `2` female; phenotype is `0`/`-9` unknown, `1` unaffected or `2` affected. Unknown values remain unknown.
- Match `--assembly`, the installed configuration, annotations and resources. Keep the legacy scientific profile and transcript mappings compatible. The SpliceAI SNV and indel files must be the same version (v1 or SpliceAI2); each version uses its own cutoffs.

Create a manifest of the existing resources. This inventories resources; it does not install them or qualify a new scientific profile:

```bash
"$PRIVA_BINARY" task manifest \
  --config "$PRIVA_CONFIG" --legacy-root "$PRIVA_ROOT" --mode raw \
  --vcf-hub-mode off --cadd-hub-mode off \
  --output "$PRIVA_RUNS/resources.json"
```

Set `PRIVA_SOFTWARE_ID` to the stable identity of the exact environment lock or tested container used for this run. For example, with Micromamba:

```bash
micromamba env export --name priva_acmg --explicit > "$PRIVA_RUNS/environment.explicit.txt"
PRIVA_SOFTWARE_ID="conda-explicit-sha256:$(sha256sum "$PRIVA_RUNS/environment.explicit.txt" | cut -d ' ' -f 1)"
```

Use the equivalent explicit lock from your manager when using Mamba/Conda. Keep the identity unchanged only while that environment remains unchanged.

## Run a cohort

```bash
"$PRIVA_NF" run "$PRIVA_ROOT/main.nf" -profile local \
  --input "$(realpath inputs/cohort.vcf.gz)" \
  --ped "$(realpath inputs/cohort.ped)" --assembly hg19 \
  --legacy_config "$PRIVA_CONFIG" \
  --resource_manifest "$PRIVA_RUNS/resources.json" \
  --software_id "$PRIVA_SOFTWARE_ID" \
  --priva_binary "$PRIVA_BINARY" \
  --annotation_hub "$PRIVA_RUNS/annotation_hub" \
  --outdir "$PRIVA_RUNS/cohort" -work-dir "$PRIVA_RUNS/work"
```

The annotated VCF and its CADD table are published under `annotation/`.

Each family's outputs carry its PED family identifier, for example
`cohort.anno.FAM1.filtered.tsv`; a run without `--ped` writes `cohort.anno.filtered.tsv`.
Families run in parallel as far as `--family_cpus` and the executor allow.

Annotation runs as one task per annotation step, in this order:

1. Preprocessing.
2. gnomAD, ClinVar, control cohort, VEP and CADD at the same time, each on its own
   copy of the preprocessed VCF.
3. A merge that copies each step's new INFO fields and header lines onto the
   preprocessed VCF in a fixed order. It refuses a step that kept a different
   record or changed anything else.

The result is the same annotated VCF and CADD table as the earlier single
annotation task, and a failed step reruns alone with `-resume`.

`--annotation_hub FOLDER` keeps each annotation
step's results per variant, so later runs annotate only variants the hub has not
seen:

1. Validation names one hub folder (lineage) per step from the resources that step
   reads and the code that step runs: its Rust file in `rust/src/pipeline_steps`,
   the Rust files that one reaches, the data files they name, and the Rust files
   behind the `priva` commands they run. A changed resource or a change
   to that code gives that step a new, empty folder; a change to another step's
   code leaves it alone (`priva annotation-hub lineages` lists what each step
   counts). The control cohort step has no folder when its counts come from the
   cohort itself.
2. `HUB_LOOKUP` splits the preprocessed VCF into stored and new variants per step.
3. Each step runs only on its new variants, or not at all.
4. `HUB_FILL` rebuilds the step's full output from stored and new results, then the
   merge runs as above; `HUB_ADD` stores the new results under the run's Nextflow
   session. A resumed run never reads its own session's files, so `-resume` reuses
   every task.

After an installation changes a resource, `--action hub_refresh` (the same options,
without `--input`) annotates the variants stored in that step's earlier folders into
its new folder, so the next cohort finds them; earlier folders are never changed.

Family tasks run prioritization in five steps: combine the family table, add the
splicing and 5′ UTR columns side by side on copies of it, join the copies (refusing
differing rows or shared columns), then assign the ACMG criteria. With the SpliceAI2
model configured, a sixth task fills the combined table's empty SpliceAI scores first
(below).

**Rows the ranking keeps.** The combined table has a row for every Ensembl transcript
within 5 kb of a variant, so an intergenic variant has none. The ACMG step then ranks:

1. Every row of a protein-coding transcript.
2. The rows of a relevant gene, whatever the transcript's biotype, when the variant
   overlaps the transcript (not its upstream or downstream flank) and has no
   protein-coding row of that gene. The relevant genes are those of the family's gene
   ranking, when it has HPO terms (phenotype gene bonus, below), and those of the
   configuration's `relevant_gene_list`; a gene in either counts. Without both lists, no
   row is added. Genes match by symbol.
3. The rows with a SpliceAI2 score of at least 0.3, of a variant without any
   protein-coding row. Runs with SpliceAI v1 scores add no such rows.

The criteria table (`.acmg.tsv`) is written before this choice and has every row.

**Phenotype gene bonus (optional, off by default).** It turns on by itself for
each family that `--phenotype_hpo_terms TERMS.tsv` gives HPO terms for (the
proband's terms); there is no separate switch. That family's variants are then
sorted with the genes' relevance to its terms:

1. `RANK_PHENOTYPE_GENES` ranks the family's genes for its terms with
   `priva hpo-gene-ranking rank-genes`, the gene ranking of llm_gene_reranker
   built into `priva` with its own commands and options. Its reference folder
   (`raw/`, `prepared/`, `hpo_graph/`) is built by install step F10
   `HPO_GENE_RANKING` and recorded as `hpo_gene_ranking_reference_dir` in the
   installed configuration; the run takes it from the resource manifest, so make
   the manifest after installing. Nothing else needs to be passed. The table has
   the columns `sample_id` (the PED family identifier) and `hpo_term` (an HPO id
   or exact term name), one row per term:

   ```
   sample_id	hpo_term
   FAM001	HP:0001250
   FAM001	Global developmental delay
   FAM002	HP:0001263
   ```

   The rankings are published under `phenotype_gene_ranking/FAMILY/`.
2. The family's ACMG task gives every gene of the ranking a bonus between 1 and 1.2,
   spread by its `total_score` on a log scale from the ranking's lowest positive score
   to its top score:
   `phenotype_gene_index = 1 + 0.2 × (0.01 + 0.99 × (log10(score) − log10(lowest)) / (log10(top) − log10(lowest)))`.
   The top gene gets 1.2, the lowest-scoring listed gene 1.002, and a gene not in the
   ranking 1.0 (every gene the HPO ranking lists is a relevant candidate).
3. A row's sort index is multiplied by the larger of this index and its relevant
   gene list weight (1.2), never by both; the table gains the column
   `phenotype_gene_index`.

A family without terms (and a run without a PED file) ranks exactly as before,
as in a run without the option; a warning names such families. Terms of families
not in the run are left out with a warning, so a mistyped family ID shows up in
both warnings. Outside Nextflow, the key `phenotype_gene_ranking: FAMILY.gene_ranked.tsv`
in the configuration of a one-family run does the same.

**Mosaic callset.** The family filter keeps a record only when every patient's
genotype has FORMAT DP of at least 6 and GQ of at least 10 (`--min_patient_dp`,
`--min_patient_gq` of `priva pedigree-filter`). A record that a patient carries
with a call DRAGEN tagged as possibly mosaic goes to a second callset,
`FAMILY.mosaic.filtered.vcf.gz`, beside the family's filtered VCF: FORMAT FT (the
person's own DRAGEN FILTER) names `MosaicLowAF` or `MosaicHardQUAL`, or FORMAT
`MOSAIC` is 1 (the person's own DRAGEN record had INFO `MOSAIC`, "Potential mosaic
variant"; fill_reference_from_gvcf `--mark-mosaic-calls` writes it). Genotypes stay
as they are. The mosaic callset goes through the same steps as its own unit, but
its ACMG step leaves out every criterion read from the family's genotypes (PS2,
PM6, PP1, PM3, BP2, BS4) and its ranking leaves out the penalty that reads the
patients' copies (`acmg-assign --no_family_segregation`), since a mosaic call's
genotype does not show how it segregates. So
every family gets two ranked tables, `*.FAMILY.filtered.tsv` and
`*.FAMILY.mosaic.filtered.tsv`, each with its evidence matrix and review workbook.
Callers that tag no call as mosaic leave the mosaic callset empty.

**De novo criteria and scope.** PS2 and PM6 are given only when every genotype they
read (the proband's, and each parent's that is called) has FORMAT GQ of at least 20
and DP of at least 6; the family table carries each person's `{sample}_GQ` and
`{sample}_DP` for this. The ranking keeps only variants in PriVA's scope: a protein
change, a splice effect, a 5′ UTR effect that UTRannotator predicts (`5UTR_consequence`,
such as a uORF start gained or a uORF frameshift; a 5′ UTR variant without one does not
count), or a SpliceAI score of at least the step's keep cutoff (0.3 for SpliceAI2). A row kept because its gene is in the family's HPO
gene ranking or the relevant gene list, though not protein-coding, stays in scope
when the variant hits an exon of that non-coding gene.

**ClinGen per transcript, and BP2/PM3 across callsets.** The ClinGen override
happens before any criterion is assigned, and on one row only: the row of ClinGen's
own transcript (the row of ClinGen's gene whose HGVSc gives ClinGen's c. change; the
canonical one when several do), else the gene's canonical row. That row takes
ClinGen's applied evidence codes. Every other row of the variant keeps PriVA's own
criteria, and the ranking takes each variant's best row as before. The ClinGen row
takes part in BP2 and PM3; where the family's strength is the higher, it replaces
ClinGen's (the two are never added). The table `priva clingen-map targets
--clinvar-vcf VCF --clingen-tab TSV --output TSV` gives ClinGen's transcript, change
and verdict per curated variant (Nextflow `--clingen_targets TSV`, configuration key
`clingen_targets`, or `priva task run --clingen-targets`); without it, the ClinGen map gives the codes and the
canonical row is used. Column `clingen_verdict` marks the ClinGen rows. A partner of
BP2 and PM3 is a row with PVS1, PS1 or PS3 at strong or above, or a ClinGen row of a
pathogenic or likely pathogenic verdict. Before BP2 and PM3, the ACMG step of a
family's own callset writes its partners to `*.FAMILY.filtered.partner.tsv` (one row
per variant and transcript, with the family's genotypes and phase sets). The
structural-variant pipeline in `sv/` writes the same table for its records. Given another callset's partner
tables (Nextflow `--partner_tables 'GLOB'`, `priva task run --partner-tables A,B`, or
the key `partner_tables`), BP2 and
PM3 also pair each variant that is not itself a partner with those partners when the
two share a transcript (Ensembl ID without version). Phase is decided in this order:
- a variant inside a deletion the patient carries on one copy is on the other copy;
- both on a single-copy chromosome is cis;
- phased genotypes count only within one phase set;
- otherwise the parents decide.

Those pairs join the table's own pairs, and the column `cross_callset_partners`
lists them. The partner table is written before BP2 and PM3 on purpose: written
after the score, each pipeline would wait for the other.

**Review workbook.** After the ACMG step, every family gets `*.filtered.review.xlsx`
(task `PRIORITIZE_WORKBOOK`): one Excel sheet with all transcript rows of its top-ranked
variants (`review_workbook_top_variants` in the configuration, 1,000 by default), for
clinical review. Fifteen columns stay in view when the sheet is scrolled: chromosome,
position, alleles, variant ID, gene, transcript, molecular consequence, ACMG criteria,
class and quantified score, the patient's HPO terms the gene matches, the phenotype gene
index, the sort index and the rank. Then come the canonical transcript, HGVS, the PEXT
value the ranking used, each member's genotype and allele depths, inheritance, ClinVar,
population and control frequencies, predictors, splicing and 5′ UTR calls, MaveDB, the
frequencies of known pathogenic variants, exact mechanism matches and the ranking
factors. Most cells are the table's values. Condensed cells: the highest gnomAD
frequency with its allele number and homozygotes; the strongest SpliceAI score with its
effect (none is named below 0.1); where the inheritance comes from, in words (for one
read from the gene's constraint, its ClinGen haploinsufficiency score and LOEUF); the
BS1 frequency cutoffs as fractions such as 1/10,000; the protein domains without
structure mappings. `priva review-workbook --help` writes one from any ranked table.

**SpliceAI2 scores for rare variants (optional, off by default).** The published SpliceAI2
tables hold every single-base change of the protein-coding genes, but only the insertions,
deletions and multi-base substitutions seen in human populations; a rare one has empty
SpliceAI columns. With `spliceai2_model_dir` (the model's weights, as `NAME/model.ckpt`)
and `spliceai2_python` (a Python with the `spliceai2` package) in the configuration, each
family gets a `SCORE_SPLICEAI2` task between the combined table and the splicing step:

1. It lists the rows whose SpliceAI columns are empty, that are not a single-base change,
   and whose gene is a scored gene (the gene context beside the SpliceAI2 files, by Ensembl
   gene ID) with the variant inside the gene's scored interval.
2. With `--annotation_hub`, scores stored by earlier runs are taken from
   `HUB/spliceai2/LINEAGE`; LINEAGE counts the scoring script, the package's version, the
   weights and the reference genome.
3. `scripts/spliceai2_score_variants.py` scores the others with the publisher's model on
   CPUs, and stores them in the hub after every 100 variants.
4. The scores are written into those rows in the columns of VEP's SpliceAI plugin; nothing
   else in the table changes. The task's provenance file gives the counts.

The weights are not part of the installation: the publisher gives them out to users who
accept its terms, which allow non-commercial research use only and no diagnostic use. One
variant takes about 0.11 CPU hours, and one model process about 17 GB (by default three
processes on 24 CPUs and 72 GB; `--spliceai2_cpus`, `--spliceai2_memory`,
`--spliceai2_time`). The step needs SpliceAI2 score files (GRCh38) and makes a new resource
manifest necessary. By hand: `priva task step --step spliceai2 --root CHECKOUT --config
CONFIG --table TABLE.tsv`.

The example `inputs/` paths are relative to the external `PRIVA_RUNS` directory; replace them with your actual input paths and assembly. Use a new output directory for changed inputs, source, resources or settings. For the same run, retain the external launch/work directories and Nextflow cache, and append `-resume`; launch-time resource checks still apply to a fully cached run.

| Profile/option | Scope |
|---|---|
| `-profile local` | Execute tasks in the active scientific environment. The installed driver limits its own Java runtime to 2 processors, so pass `--local_cpus N` when tasks need more (for example the CPUs of the Slurm job running the driver) |
| `-profile slurm` | Submit tasks to Slurm; set `--slurm_queue`, optional `--slurm_account`, and optional `--slurm_cluster_options` for other sbatch flags. Write values that start with `-` as `--slurm_cluster_options='--constraint=NAME'`; with a space instead of `=`, Nextflow reads the value as a separate flag |
| `--annotation_cpus`, `--family_cpus` | Task CPU allocations; corresponding memory/time parameters are in `nextflow.config`. VEP and CADD steps use `--annotation_cpus`; the other annotation steps and the merge use `--annotation_step_cpus` (default 2), so they can run beside VEP and CADD |
| `-profile apptainer` | Requires an explicitly selected tested `--container_image` and matching software identity. Tasks run with `--cleanenv`, so they use the image's tools; bind the cache, data and input folders with `--container_run_options='-B /path'`. Build the image from [priva_acmg.def](priva_acmg.def) |
| `-profile task_readonly` | Optional Linux Bubblewrap task filesystem boundary; it cannot be combined with `apptainer` |
| `-profile test -stub-run` | Synthetic wiring only; its outputs are not scientific results |
| `--phenotype_hpo_terms` | The optional phenotype gene bonus, above (needs install step F10); the ranking task asks for 1 CPU, 4 GB and 1 hour. Its genes also keep their non-coding rows in the ranking |
| `--spliceai2_cpus`, `--spliceai2_memory`, `--spliceai2_time` | Each family's SpliceAI2 scoring task, above (default 24 CPUs, 72 GB, 24 hours); it runs only with `spliceai2_model_dir` in the configuration |

Keep scientific worker counts in the legacy configuration's `threads` and
`threads_per_fam`; set task CPU allocations independently. Family tasks need at
least `threads_per_fam` CPUs. Raw VEP profiles need `threads + 2` CPUs, for
example 24 CPUs for 22 configured forks. CADD's RegSeq feature columns, and
rarely RawScore, can differ in the last printed decimal with the number of CPUs
CADD can see (1e-06, in 21 of 13,825 rows between 12 and 24 CPUs; PHRED and every
family output were unchanged). With the local executor a task sees every CPU of
the machine or job, so compare runs made with the same CPU count. Likewise VEP's
`HGNC_ID` can be empty for a few transcripts at higher `threads` (410 of the CSQ
entries of 86,498 AlphaMissense records between 2 and 10 forks); PriVA does not
read `HGNC_ID`.

## Read the outputs

| Directory | Contents |
|---|---|
| `annotation/` | The annotated VCF/index and its CADD table |
| `variants/` | Per family: the filtered VCF/index and matching CADD table, and the same for its mosaic callset (`*.mosaic.filtered.*`) |
| `prioritization/` | Per family and callset: `*.filtered.tsv` ranked transcript rows, `*.filtered.acmg.tsv` evidence matrix and `*.filtered.review.xlsx` review workbook; the mosaic callset's files are named `*.mosaic.filtered.*` |
| `pipeline_info/` | Input/resource bundle, provenance of each task (family tasks carry the family in the name) and Nextflow execution reports |

`ACMG_criteria` records applied evidence; `ACMG_quant_score` is the posterior under PriVA's ACMG model; `ACMG_class` is its classification. `sort_index` additionally includes control, inheritance, gene-list and expression weighting. Read `variant_rank` with allele/variant identifiers and transcript columns, since several transcript rows can represent one variant. The default `apply_clingen_override: true` uses curated ClinGen criteria in place of PriVA-derived criteria on the one row of ClinGen's transcript (or the gene's canonical row) where available; column `clingen_verdict` marks that row. These outputs support evidence review, not a diagnosis by themselves.

## Scientific resources and the PriVA program

Managed VEP116 mappings use Ensembl BioMart116; GRCh37 retains its GRCh37 annotation-base75 lineage and is not a GRCh38 fallback. [HCSeeker](data/HCSeeker/README.md) originates in GRCh38 protein space; [gnomAD RMC](data/gnomAD_RMC/README.md) originates in GRCh37, with derived opposite-assembly protein-coordinate tables. [GoFCards](data/gofcards/README.md) starts from GRCh37 variant records and includes derived GRCh38 representations; exact variant evidence is not a whole-gene mechanism assertion. Preserve assembly, transcript and source provenance when choosing these resources.

PriVA's own pipeline steps run in one compiled program, `priva`, built from [`rust/`](rust/CONVERSION.md): variant IDs, the CADD hub cache, family filtering, the combined annotation table, the SpliceAI version check and cache registration, splicing and UTR interpretation, and the whole ACMG step (criteria, scoring and ranking). CADD scores come from upstream `CADD.sh`. [`rust/CONVERSION.md`](rust/CONVERSION.md) records how each step was compared with the Python script it replaces. PM5 deliberately follows residue rules that the Python script does not have; it reads an index of the confident pathogenic ClinVar protein changes (`clinvar_pm5_index`), which the installation builds from the VEP-annotated ClinVar VCF.

`bootstrap_priva_rust.py install` (step 3 of the installation) builds `priva` beneath `cache_root/runtime/priva-rust/<identity>/bin/priva`, and the installation saves that path as `priva_binary` in the configuration. New installations include the source-derived dependency notices in the sibling `licenses/` directory; keep these notices with the executable when distributing it. A run uses the configuration's `priva_binary`; `priva task step`, which runs one pipeline step by hand, runs the `priva` commands of that step with the environment variable `PRIVA_BINARY`, else with itself. The Nextflow resource manifest pins the program's SHA-256; a rebuilt program needs a new manifest and output directory. Inspect the installed program and its build record with:

```bash
python "$PRIVA_ROOT/scripts/bootstrap_priva_rust.py" check \
  --source-root "$PRIVA_ROOT" --cache-root "$PRIVA_CACHE"
```

For a manual build with the pinned Rust toolchain, then select it for one shell session:

The native build also needs a C compiler, `pkg-config`, the Expat development
files and the static libyaml library/header (version 0.2.5 or newer). Set
`PKG_CONFIG_PATH` when these are installed outside the default search paths.

```bash
export CARGO_TARGET_DIR="$PRIVA_RUNS/rust-build"
(cd "$PRIVA_ROOT/rust" && cargo build --release --locked --bin priva)
export PRIVA_BINARY="$CARGO_TARGET_DIR/release/priva"
"$PRIVA_BINARY" --version
```

For an explicit AlphaMissense table conversion, use:

```bash
"$PRIVA_BINARY" alphamissense-vcf build \
  --input AlphaMissense_hg38.tsv.gz --output AlphaMissense_hg38.vcf.gz
```

This optional procedure retains the original table projection, index contig
order, duplicate rows and literal score strings. It requires BGZF input with an
index at `INPUT.tbi` and `bgzip`/`tabix` on `PATH`; it does not change installer
calls. Paths are passed literally to those programs. As with the original
Python procedure, child command failures are reported but do not make the
conversion command fail: validate the resulting VCF and index before use.

The optional Conservation resource guard uses the installed Perl
`Bio::DB::BigFile` reader and an indexed reference FASTA:

```bash
"$PRIVA_BINARY" conservation-resource validate \
  --input conservation.bw --assembly GRCh38 --reference reference.fa \
  --tool-prefix "$CONDA_PREFIX/bin"
```

`--tool-prefix` is the bin directory of the selected scientific environment;
it binds the Perl selection independently of where `priva` is installed.
The original PATH fallback applies if that directory contains no Perl file.
`publish` takes the same options plus `--source-url URL --publish-to FINAL`.
It validates before creating a hard link, refuses an existing final path,
then removes the staging name. A failed unlink leaves both names intact.
`bsd-sum --input FILE` exposes the original `sum -r` checksum procedure.
These checks establish resource identity and integrity, not scientific
qualification. The installer and LoFtee callers run these procedures, passing
the directory of the `python` on `PATH` as `--tool-prefix`.

The optional resource inventory reads an explicitly selected registry:

```bash
PYTHONHASHSEED=42 "$PRIVA_BINARY" cache-resources validate \
  --registry cache_resources.json --check-routes
PYTHONHASHSEED=42 "$PRIVA_BINARY" cache-resources refresh-plan \
  --registry cache_resources.json --resource alphamissense_prescores
```

`list`, `list --refreshable` and `show --resource NAME` use the same registry
option. A route check reads `conf/install_steps.json` beside the resolved
registry and checks that every install step a resource names is there. These
commands never execute a refresh or read cache payloads.
An explicit `PYTHONHASHSEED` retains CPython 3.12 string-set iteration order. The native interface
requires the registry path independently of its binary installation directory.
Route sets with multiple non-string entries or competing missing string routes,
JSON integers outside 128 bits, lone surrogate strings, deep nesting and
interpreter recursion limits remain outside this optional interface's compatibility scope.

The optional acquisition-source helper validates an explicitly selected input:

```bash
"$PRIVA_BINARY" mechanism-source validate --kind clingen_erepo --input source.tsv
"$PRIVA_BINARY" mechanism-source record-source --input source.tsv --url "$SOURCE_URL"
"$PRIVA_BINARY" mechanism-source check-source --input source.tsv --url "$SOURCE_URL"
```

Other validation kinds are `clingen_dosage`, `clingen_dosage_runtime`,
`g2p_ddg2p` and `orphadata`. The strict runtime column checks remain distinct
from the flexible acquisition formats. `record-source` publishes an adjacent
`.source.json` receipt through a private temporary sibling; an unsuccessful
publication retains that sibling. `check-source --receipt JSON --metadata-only`
checks pending receipt metadata without opening the source. An ordinary check
hashes the complete source before comparing its receipt.

These commands acquire no data. Genuine bundled resources retain their
existing existence/nonzero-only reuse policy, and installer/source-builder
callers continue to use `scripts/mechanism_source_input.py`. JSON integers
outside 128 bits, lone surrogate strings and excessive nesting remain outside
the optional native receipt reader's compatibility scope.

For an explicit build from already prepared G2P and Orphadata inputs:

```bash
"$PRIVA_BINARY" gene-mechanism prepared --raw-dir /path/to/raw \
  --disease-scope-registry /path/to/disease_scope.tsv.gz \
  --output /path/to/gene_pathogenic_mechanism_evidence.tsv
```

The raw directory contains `AllG2P.csv` and `orphadata/en_product6.xml`.
G2P rows precede Orphadata rows; source MONDO IDs retain precedence over
registry mappings. Supply `--g2p-ddg2p-url` or `--orphadata-gene-disease-url`
when those prepared sources have an explicitly selected URL. As in the Python
builder, an incompatible explicit source aborts, while a default-source parse
error is reported and the remaining source is tried. Missing sources produce
no rows. Omitting the registry option skips condition-identity enrichment.

`parse --kind g2p|orphadata --input FILE --output TSV` exposes each source
parser and writes the intermediate unified schema. `attach --input TSV
--disease-scope-registry TSV --output TSV` attaches registry identity while
preserving the input column order. Output uses the original deterministic
`.tmp` sibling and retains an identical destination's mode and modification
time. These procedures acquire no sources; refresh decisions, locking,
acquisition and manifest publication remain in the Python builder. Installer
callers continue to use `scripts/build_gene_pathogenic_mechanism_cache.py`.

The optional `indexed-plugin-cache` helper validates a selected BGZF table and
repairs only its adjacent tabix index through a temporary alias. It retains the
publisher's coordinate, comment and skipped-header settings. `format-primate`
accepts an explicitly selected PrimateAI source and assembly, uses GNU sort and
bgzip, and publishes a locked, source-bound managed copy under `--cache-dir`.
Both procedures require the existing `bgzip` and `tabix` tools on `PATH`;
formatting also requires GNU `sort`.

```bash
"$PRIVA_BINARY" indexed-plugin-cache ensure-index \
  --input selected.tsv.bgz --kind primateai
"$PRIVA_BINARY" indexed-plugin-cache format-primate \
  --input PrimateAI.tsv.gz --cache-dir "$CACHE_ROOT/PrimateAI" \
  --assembly GRCh38 --threads 4
```

The installer runs these commands in place of
`scripts/indexed_plugin_cache.py`. The native helper retains that script's
runtime exit code 1; argument errors exit 2. Native help
uses the native command layout. The portable comparators
`rust/tests/indexed_plugin_cache_compare.py` and
`rust/tests/indexed_plugin_cache_edges.py` use private fixtures with the actual
tools, including cleanup and subprocess-failure checks. Permission fixtures
must run as an ordinary user, without elevated filesystem privileges.

The optional AlphaMissense complete-annotation helper checks the selected
producer, official VEP/Perl environment, inputs and published VCF/index pairs:

```text
Selected config + producer + environment
                  │ capture
                  ▼
Expected input identities + prepared VCF/index pairs
                  │ publish / recover
                  ▼
Complete base + receipt ── check ──┬─ restore → runtime VCF/index
                                 └─ motif-binding + preserved motif/lineage
                                                     │ adopt-motif
                                                     ▼
                                              Published motif pair
```

```bash
"$PRIVA_BINARY" alpha-annotation-base capture \
  --config "$PRIVA_CONFIG" --source-root "$PRIVA_ROOT" --output expected.json
"$PRIVA_BINARY" alpha-annotation-base check \
  --config "$PRIVA_CONFIG" --source-root "$PRIVA_ROOT"
```

| Procedure | Purpose and additional options |
| --- | --- |
| `path` | Show the configured complete base path. |
| `capture`, `check` | Record current dependencies or check the existing base receipt. `capture` accepts `--output JSON`. |
| `publish` | Publish already completed VCFs with `--staged-converted VCF --staged-annotation VCF --expected-inputs JSON`. |
| `recover`, `restore` | Finish an interrupted ordered publication, or copy the verified complete base back to the runtime path. |
| `adopt`, `runtime-associated` | Import an explicitly evidenced completed base with `--lineage JSON`, or check its closed runtime association. |
| `motif-binding`, `motif-check` | Compute the current motif producer binding, or check it with `--artifact FILE`. |
| `adopt-motif` | Publish a preserved motif pair using `--artifact FILE --lineage JSON --mapping TSV` and ordered repeated `--input FILE` options. |
| `motif-runtime` | Observe the selected scientific Python interpreter and imported package files. |

All except `motif-runtime` require `--config YAML --source-root CHECKOUT`;
`--base VCF` selects an explicit complete base. These procedures run neither
VEP annotation nor model generation. They require the existing tools and
scientific environment named by the original helper. `--python PYTHON`
(default `python` on `PATH`) identifies the actual Python environment for
motif provenance. The runtime observer imports the original six packages to
identify their loaded modules and installed files.

Motif adoption uses the native BioMart identity and receipt-check API.
`--helper-root CHECKOUT` selects its pinned source assets and canonical bundle
context, and defaults to `--source-root`; it may differ from the scientific
producer checkout. Pair staging, identity checks, locking and publication are
native. The Python interpreter remains the observer of the original scientific
package environment. No acquisition or scientific rebuild is a fallback, and
genuine bundled snapshots retain existence/nonzero-only reuse admission.

YAML anchors, aliases, merge keys and flow mappings are supported by the safe
libyaml reader. Ignored JSON receipt extras are syntax-checked without imposing
native scalar limits on them; compared fields still require complete equality.
Values returned or written use the native metadata representation, so arbitrary
size integers, unpaired Unicode surrogates and deeply nested selected values
remain outside that profile. Selected YAML date/binary/set values are outside
the scalar configuration profile. Original Python callers remain unchanged.
The portable comparator is `rust/tests/alpha_annotation_base_compare.py`.

The optional mapped-artifact publisher preserves the original motif/PM1
publication transaction. It runs an explicitly selected scientific command in a
private directory beside the target, changing only its single `--output` value.
The producer's bytes and their mapping receipt are then published in this order:

```text
Selected mapping + producer + config
                  │ run (external scientific command)
                  ▼
Private artifact + mapping receipt
                  │ pending marker → artifact rename → receipt rename
                  ▼
Selected pair ── recover → finish only the recorded ordered transaction
```

```bash
"$PRIVA_BINARY" mapped-artifact context \
  --helper-root "$PRIVA_ROOT" --config "$PRIVA_CONFIG" \
  --artifact "$ARTIFACT" --mapping "$MAPPING" \
  --cache-root "$CACHE_ROOT" --output-dir "$OUTPUT_DIR" \
  --assembly hg38 --kind pm1 \
  --producer "$PRIVA_ROOT/scripts/prepare_pm1_regions.py" \
  --input "$RMC_TABLE" --input "$HCSEEKER_TABLE"
```

Use the same options with `recover` for process-interruption recovery.
`run` additionally requires `--expected-identity JSON`, followed by `--` and the
original producer argument vector, including exactly one `--output "$ARTIFACT"`.
Obtain that identity with `priva biomart identity --helper-root CHECKOUT
--mapping TSV` and the same ordered `--input` options. `--python PYTHON` selects
the producer interpreter and defaults to `python` on `PATH`. Commands and paths
are passed literally; shell fragments are not interpreted.

`adopt-native --source FILE --lineage JSON_FILE` copies a preserved completed
artifact without modifying its original pair. `--native-lineage JSON_FILE`
explicitly binds that lineage file into publication metadata. Motif procedures
can supply `--annotation-base VCF` to retain the complete-base scientific
binding, including the original Python runtime observation. The original
lineage admission remains the caller's responsibility; adoption does not infer
scientific provenance from an unreceipted file.

The publisher uses native BioMart checks directly. Source assets identify the
qualified helpers and scientific producers; they are not a Python publication
fallback. Failed private stages remain available, directory locks are
nonblocking, and only the three original ordered pair states can recover.
Ignored JSON metadata is validated losslessly; pending receipt comparisons
retain complete equality. The installer publishes PM1 regions with
`--native-producer pm1-regions`; the AlphaMissense motif caller and the
scientific commands remain unchanged. The portable comparator is
`rust/tests/mapped_artifact_compare.py`; its byte producers and interrupted
transactions are transport fixtures, not scientific production acceptance.

The optional DAS completion checker uses the same version-3 receipts as the
Python helper:

```bash
"$PRIVA_BINARY" das-install-state capture --profile hg38 \
  --input /cache/AlphaMissense/domain_statistics.rkyv \
  --source analysis=scripts/am_pick_intolerant_domains.py \
  --parameter threads=8
```

`check` also takes `--receipt JSON` and one or more `--output FILE` options.
`record` additionally requires `--expected-inputs JSON` from the preceding
capture; it publishes only the completion receipt after all selected identities
still match. Repeat `--input`, `--source`, `--bundled` and `--parameter` in their
original order. Source roles use content hashes; `--bundled ROLE=FILE` checks
only existence and nonzero size. A completion receipt does not establish
scientific qualification. The installer records native DAS builds with
`priva das-install-state`, binding `priva builder-identity` output for
`das-domains`, `alphamissense-domain` and `alpha-exon-history` as source roles;
completed Python DAS outputs of an existing installation keep their Python
receipt check for one transition.

For a separately prepared, complete ClinVar consumer-equivalence proof,
`priva das-input-continuity check` verifies the original DAS receipt and its
continuity sidecar without regenerating any scientific output. Use the same
ordered input/source/bundle/parameter/output options as above, plus
`--receipt JSON --continuity JSON --checker-source scripts/das_input_continuity.py`.
The checker source must match the version embedded in the executable; it is
hashed as a provenance asset and is never executed. `record` additionally takes
`--old-input FILE --new-input FILE --proof JSON --proof-sha256 HEX`. It publishes
only a non-overwriting continuity certificate after all proof bindings pass.
This optional interface supports UTF-8 JSON (including its BOM); other byte
encodings, non-string filesystem paths and the JSON limits above remain outside
its compatibility scope. Existing installer callers remain unchanged.

The opt-in domain procedures read an already annotated AlphaMissense VCF:

```bash
"$PRIVA_BINARY" alphamissense-domain build \
  --vcf AlphaMissense.annotated.vcf.gz --output domain-statistics.parquet
"$PRIVA_BINARY" domain-metadata build \
  --vcf AlphaMissense.annotated.vcf.gz --output domain-metadata.parquet --assembly GRCh38
```

For large inputs, run `chromosome --vcf VCF --chrom CONTIG --output PARQUET`
separately for each header contig, then `merge --input FIRST --input SECOND ...
--output PARQUET` in literal header order, including empty contigs. Both
procedures support that interface and `check --input PARQUET [--vcf VCF]`.
`build` uses the sequential source route; `--threads >1` selects indexed
chromosome order. Use separate chromosome processes for parallel execution.

Metadata `--assembly` enables source-associated reuse with an adjacent
`.source.json` receipt. Without it, extraction is fresh. Repeated
`--target-domain PATH` options restrict fresh metadata extraction; an associated
warm cache retains its producing target selection, as in the Python wrapper.
These commands write typed Parquet/zstd intermediates. Installer and DAS
callers retain their current routes. See the
[domain intermediate format](rust/CACHE_FORMATS.md#alphamissense-domain-intermediates-parquet-schema-2).

For native DAS preparation, the optional `alpha-exon-history` procedure retains
exon construction and serialization order beside the statistics. It supports
separate chromosome jobs and a header-ordered merge with an explicit Python
hash seed. See the [exon-history interface](rust/CONVERSION.md#native-alpha-exon-history-companion).
This does not change the current installer route or existing caches.

To build the gene pathogenic-AF cache directly from an existing indexed ClinVar
VCF, use the optional procedure:

```bash
"$PRIVA_BINARY" clinvar-gene-af build \
  --vcf clinvar.annotated.vcf.gz --output clinvar.gene-af.rkyv --threads 4
```

It retains the Python producer's filtering, first equal-AF winner, ordered
record fields and partial accumulated-AF snapshot. TBI and CSI indexes are
supported. `chromosome --vcf VCF --chrom CONTIG --output RKYV` builds one
contig; `merge --input FIRST_RKYV --input SECOND_RKYV --output RKYV` combines
completed shards in the supplied order, which must match the VCF header.
The original repeated-gene/`None` merge failure is preserved. The output uses
schema 6 version 1, or version 2 when a Boolean value survives; see the
[gene-AF format](rust/CACHE_FORMATS.md#clinvar-gene-af-values-schema-6-version-2).
Installer callers continue to select their existing producer.

To build the amino-acid and splice caches together from an existing indexed
ClinVar VCF:

```bash
"$PRIVA_BINARY" clinvar-aa-splice build \
  --vcf clinvar.annotated.vcf.gz \
  --aa-output clinvar.aa.rkyv --splice-output clinvar.splice.rkyv --threads 4
```

`chromosome` takes the same inputs plus `--chrom CONTIG`. Use `merge` with
repeated `--aa-input AA_SHARD --splice-input SPLICE_SHARD` pairs in VCF header
order, followed by `--aa-output` and `--splice-output`. Both caches retain the
producer's annotation order and duplicate observations. The splice cache uses
[schema 2 version 2](rust/CACHE_FORMATS.md#clinvar-splice-records-schema-2-version-2)
only when missing fields or partial SpliceAI dictionaries require it.
Processing completes before either output is written; AA is published first.
Each archive is checked and published atomically, so a later splice publication
failure leaves the completed AA archive. Output paths must be distinct from
one another and the inputs. This procedure is opt-in; installer callers keep
their existing producer.

The optional annotation contract exposes header, native cache-shape and
completion-receipt checks separately:

```bash
"$PRIVA_BINARY" clinvar-contract header \
  --vcf clinvar.annotated.vcf.gz --stage complete
"$PRIVA_BINARY" clinvar-contract cache --input clinvar.aa.rkyv --kind aa
"$PRIVA_BINARY" clinvar-contract pair-check \
  --vcf clinvar.annotated.vcf.gz \
  --producer "$PRIVA_ROOT/scripts/stat_aachange_clinvar.py" \
  --contract-source "$PRIVA_ROOT/scripts/clinvar_annotation_contract.py" \
  --aa clinvar.aa.rkyv --splice clinvar.splice.rkyv --receipt pair.complete.json
```

Header stages are `aa`, `gene`, `af`, `vep` and `complete`; only the header is
read. Cache kinds are `aa`, `splice`, `gene-af`, `exon-af` and `gene`. Native
archive admission follows the existing schema readers, followed by the Python
helper's nonempty/nested-shape checks. The Python checker accepts some value
types that these archive schemas cannot represent; this command does not widen
the cache formats or create pickles.

Use `pair-capture --captured CAPTURE.json` before building the AA/splice pair,
then `pair-complete --captured CAPTURE.json` with the same arguments afterwards.
Both commands require `--receipt`; capture leaves that receipt untouched.
Pass `--config CONFIG.yaml` to include the active configuration in the alias
checks. The pair association records path/target/inode/size/timestamps for the
VCF, its existing CSI/TBI indexes and the two outputs, plus the original Python
producer and contract asset hashes. Those assets are read, never executed by
the native command. `af-paths-check --vcf VCF --config YAML --gene GENE --exon EXON`
exposes the separate AF output-path preflight. Existing installer callers keep
the Python contract.

For an explicit SpliceVault GRCh38-to-GRCh37 table conversion, use:

```bash
"$PRIVA_BINARY" splicevault-convert \
  --input_tsv SpliceVault_data_GRCh38.tsv \
  --output_tsv SpliceVault_data_GRCh37.tsv \
  --chain_file "$PRIVA_ROOT/data/liftover/hg38ToHg19.over.chain.gz" \
  --reference_fasta /path/to/hg19.fa --temp_dir /path/to/temp \
  --chunk_size 50000
```

This optional procedure requires upstream `CrossMap` on `PATH` and an indexed
target FASTA. It retains the original chunk boundaries, per-chunk type inference,
duplicate-ID updates and row order; each chunk calls CrossMap VCF, then BED.
Keep the default chunk size for the installed resource profile. Output is an
unsorted table; the installer's subsequent sort, BGZF compression and indexing
remain separate. The GRCh37 installer route runs this command.

Input must be plain UTF-8 TSV. Output compression follows the filename suffix:
`.gz`, `.bz2`, `.xz`, `.zst`, `.zip`, `.tar`, `.tar.gz`, `.tar.bz2` or `.tar.xz`;
other names produce plain TSV. Each chunk appends a new compressed stream or
archive member as in pandas. ZIP retains duplicate member names. Compressed TAR
retains the original limitation: a second chunk fails when pandas' append mode
reopens the first archive without decompression. Compression bytes and generated
timestamps can differ while decompressed table data and member order agree.
ZIP64 archives can also differ from pandas in central-directory size/offset
extensions and version metadata; do not assume byte-identical archive encoding.
A runtime failure exits 1 and may leave the completed output prefix; argument errors exit 2.
Temporary VCF/BED files are removed in the original order, while CrossMap's
unmapped sidecars remain available in the temporary directory.

The optional gene-statistics builder consumes an annotated ClinVar VCF and the
same ClinVar summary and MANE tables as `scripts/clinvar_stat_variants.py`:

```bash
"$PRIVA_BINARY" clinvar-gene-stats build \
  --vcf clinvar.annotated.vcf.gz \
  --clinvar-summary variant_summary.txt.gz --mane-summary MANE.summary.txt.gz \
  --output clinvar.gene-stat.rkyv --threads 8 \
  --python-hash-seed "$REFERENCE_HASH_SEED" \
  --completion-order reference-completion.json
```

The hash seed must match the explicitly seeded Python reference profile
(CPython 3.12, 64-bit little-endian). It cannot recover an unknown historical
random seed. A completion trace contains the input VCF's `vcf_sha256` and an
`order` array of zero-based record ordinals, each appearing exactly once.
Without `--completion-order`, workers are collected as they finish;
`--completion-trace NEW_JSON` records that order. Order can affect the selected
gene symbol and numeric coercion, so independently timed executions are not
guaranteed to produce identical values. `--config YAML` reads the existing
donor-loss cutoff; `--donor-loss-cutoff FLOAT` supplies it explicitly.

`--allele-transcript-map PICKLE` can replace the two table options when reusing
an independently verified output of the original transcript-map procedure.
It accepts a plain dictionary, including gzip-compressed input, through the
restricted reader. `merge --input FIRST_RKYV --input SECOND_RKYV --output RKYV`
combines completed shards in the supplied VCF header order and requires
disjoint gene keys. For genes spanning shards, use the whole-input builder.
Nested dictionary order, typed symbols and set membership are retained;
[schema 5 version 2](rust/CACHE_FORMATS.md#clinvar-gene-symbols-schema-5-version-2)
is used only for nontext symbols. Installer callers keep the existing producer.

Procedure errors report an exception category and exit status 1. CLI, trace and
path admission failures use exit status 2. The native reader does not invoke
the Python progress-estimation command, so missing tools used only by that
command do not make the native builder fail.

The Python scripts remain in `scripts/`. To run a step with its Python script again, revert the commit that switched it (titled "Call priva for the per-sample preparation steps", "Call priva for the splicing and UTR interpretation" or "Call priva acmg-assign for the ACMG step"); each restores the Python command lines and their freshness checks together, and the outputs of the two routes are interchangeable. Use a new output folder after switching either way.

See [LICENSE](LICENSE) for Apache 2.0 with the Commons Clause condition and commercial licensing, including clinical/diagnostic applications. Third-party resources retain their own terms, including the [CADD license](scripts/cadd_scripts/CADD-LICENSE).
