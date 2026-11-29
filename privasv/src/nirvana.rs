//! Reads a Nirvana JSON file into flat tables.
//!
//! Nirvana (Illumina Connected Annotations) writes one JSON file: a header
//! line, one position object per line, then a genes section. The reader
//! streams it once and writes, with <stem> in front:
//!
//!   _Nirvana_Records.tsv.gz        one row per record
//!   _Nirvana_Rows.tsv.gz           one row per record and transcript
//!   _Nirvana_Genes.tsv             the genes section
//!   _Nirvana_Evidence.tsv.gz       one row per record: what Nirvana's data
//!                                  sources say about it (see evidence.rs,
//!                                  which also writes the links and entries
//!                                  tables of the sources that list entries)
//!   _Transcripts.txt               transcript IDs of the rows, for
//!                                  nmd_projector's -i option
//!   _Nirvana_Reader_Counts.tsv     versions and counts
//!
//! The VCF ID (Nirvana's position field 'id') is written as variant_id; with
//! chrom and pos it is the key that joins these rows to nmd_projector's
//! table. Alleles and genotypes are not written; for a multi-person file a
//! record carries two counts only: the people with a genotype call, and the
//! people whose genotype holds a non-reference allele ('.' when the file has
//! no sample columns).
//!
//! Nirvana 3.25.1 sets isManeSelect only on RefSeq entries. For Ensembl
//! entries the MANE Select transcripts come from --mane-select-ids (the
//! transcript-lists step).
//!
//! Every useful annotation value is read (user, 23 November 2026). What is
//! left out is counted in the count file under left_out: person-level values
//! (the family step reads them from the VCF), bases (alleles, codons, amino
//! acids, Nirvana's variant name), somatic cancer sources, the older ClinVar
//! copy, and scores Nirvana gives to single-base records only.
//!
//! Filter A reads the record table's column protein_coding_transcripts:
//! the number of the record's --source entries whose ID is in
//! --protein-coding-ids and whose consequence terms are not all in
//! --outside-consequences (the record lies beside them); '.' without the
//! list. Nirvana's own type 'mRNA' is not used for this: it also covers
//! Ensembl's nonsense-mediated-decay, non-stop-decay and protein_coding_LoF
//! transcripts.
use crate::evidence::{self, Entries, Fields};
use crate::gtf::bare;
use crate::io::{create, create_gz, finish_gz, open, put_str, read_lines, Res};
use crate::text::{item, repr, write_items, Tally, EMPTY};
use clap::Args as ClapArgs;
use serde::Deserialize;
use serde_json::Value;
use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct Args {
    /// Nirvana JSON, plain or .gz
    #[arg(long)]
    pub json: String,
    /// Start of every output file name
    #[arg(long)]
    pub stem: String,
    /// Transcript source to keep
    #[arg(long, default_value = "Ensembl")]
    pub source: String,
    #[arg(long, default_value = "mane_select", value_parser = ["mane_select", "canonical", "all"])]
    pub transcript_set: String,
    /// MANE Select transcript IDs, one per line; versions are ignored
    #[arg(long)]
    pub mane_select_ids: Option<String>,
    /// Transcript IDs the annotation types protein_coding, one per line
    #[arg(long)]
    pub protein_coding_ids: Option<String>,
    /// Comma-separated Nirvana bioType values to keep, or 'all'
    #[arg(long, default_value = "mRNA")]
    pub biotypes: String,
    /// A transcript whose consequence terms are all in this list lies beside
    /// the record and is dropped; 'none' keeps every transcript
    #[arg(long, default_value = "upstream_gene_variant,downstream_gene_variant")]
    pub outside_consequences: String,
    /// Required start of header.annotator; 'any' accepts every version
    #[arg(long, default_value = "Illumina Connected Annotations 3.25")]
    pub annotator_prefix: String,
    #[arg(long, default_value = "GRCh38")]
    pub assembly: String,
    /// The entries a source lists for a structural variant: 'related' keeps
    /// the ones the link rule passes (see evidence.rs), 'all' keeps every
    /// one, marked
    #[arg(long, default_value = "related", value_parser = ["related", "all"])]
    pub evidence_links: String,
    /// Least mutual overlap (Nirvana's reciprocalOverlap) of a kept link
    #[arg(long, default_value_t = 0.5)]
    pub min_mutual_overlap: f64,
    /// Least share of an entry inside the record (Nirvana's
    /// annotationOverlap) for a classified entry to count as inside it
    #[arg(long, default_value_t = 0.999)]
    pub min_inside_share: f64,
}

const RECORD_COLUMNS: [&str; 21] = ["variant_id", "chrom", "pos", "end", "variant_type", "sv_length",
    "ref_length", "alt_length", "alt_symbol", "quality", "filters", "ci_pos", "ci_end", "breakend_event_id",
    "transcripts_total", "transcripts_kept", "mate_chrom", "mate_pos", "cohort_people_called",
    "cohort_people_with_record", "protein_coding_transcripts"];
const ROW_COLUMNS: [&str; 28] = ["variant_id", "chrom", "pos", "end", "variant_type", "transcript_id", "gene_id",
    "gene_name", "biotype", "source", "consequence", "impact", "exons", "introns", "cdna_position", "cds_position",
    "protein_position", "hgvsc", "hgvsp", "protein_id", "is_canonical", "is_mane_select", "complete_overlap",
    "gene_fusion_count", "gene_fusion_in_frame", "is_junction_preserving", "amino_acid_conservation",
    "gene_fusion_in_frame_partners"];
const GENE_COLUMNS: [&str; 19] = ["gene_name", "ensembl_gene_id", "hgnc_id", "ncbi_gene_id", "gnomad_pli",
    "gnomad_loeuf", "gnomad_mis_z", "gnomad_syn_z", "clingen_haploinsufficiency", "clingen_triplosensitivity",
    "clingen_gene_validity", "omim_mim_numbers", "gnomad_p_rec", "gnomad_p_null", "gnomad_constraint_transcript",
    "clingen_validity_details", "omim_phenotypes", "omim_inheritances", "cosmic_role_in_cancer"];
const GENE_KEYS: [&str; 9] = ["name", "ensemblGeneId", "hgncId", "ncbiGeneId", "gnomAD", "clingenDosageSensitivityMap",
    "clingenGeneValidity", "omim", "cosmic"];
const GENOME: [&str; 8] = ["af", "an", "ac", "hom", "failed_filter", "coverage", "groups", "sexes"];
const TOPMED: [&str; 5] = ["af", "an", "ac", "hom", "failed_filter"];
const ONE_KG: [&str; 4] = ["af", "an", "ac", "groups"];
const EVIDENCE_COLUMNS: [&str; 52] = ["variant_id", "chrom", "pos", "end", "variant_type", "annotated_as",
    "cytogenetic_band", "in_low_complexity_region", "dbsnp_ids", "regulatory_regions", "regulatory_region_types",
    "regulatory_consequences", "promoter_ids", "gnomad_genome_af", "gnomad_genome_an", "gnomad_genome_ac",
    "gnomad_genome_hom",
    "gnomad_genome_failed_filter", "gnomad_genome_coverage", "gnomad_genome_groups", "gnomad_genome_sexes",
    "gnomad_exome_af", "gnomad_exome_an", "gnomad_exome_ac", "gnomad_exome_hom", "gnomad_exome_failed_filter",
    "gnomad_exome_coverage", "gnomad_exome_groups", "gnomad_exome_sexes", "topmed_af", "topmed_an", "topmed_ac",
    "topmed_hom", "topmed_failed_filter", "onekg_af", "onekg_an", "onekg_ac", "onekg_groups", "spliceai_genes",
    "spliceai_max_score", "spliceai", "known_fusions", "known_fusion_details", "clinvar_entries",
    "clinvar_same_allele_entries", "clingen_entries", "clingen_dosage_entries", "decipher_entries",
    "gnomad_sv_entries", "gnomad_cnv_entries", "onekg_sv_entries", "mitomap_entries"];

type Str<'a> = Option<Cow<'a, str>>;

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase", default)]
struct Position<'a> {
    #[serde(borrow)]
    id: Str<'a>,
    #[serde(borrow)]
    chromosome: Str<'a>,
    position: Value,
    sv_end: Value,
    #[serde(borrow)]
    alt_alleles: Option<Vec<Cow<'a, str>>>,
    #[serde(borrow)]
    ref_allele: Str<'a>,
    sv_length: Value,
    quality: Value,
    #[serde(borrow)]
    filters: Option<Vec<Cow<'a, str>>>,
    ci_pos: Value,
    ci_end: Value,
    #[serde(borrow)]
    breakend_event_id: Str<'a>,
    #[serde(borrow)]
    cytogenetic_band: Str<'a>,
    #[serde(borrow)]
    samples: Option<Vec<Sample<'a>>>,
    #[serde(borrow)]
    variants: Option<Vec<Variant<'a>>>,
    // the sources that list their entries for a structural variant, in the
    // order of evidence::SOURCES
    #[serde(borrow)]
    clinvar: Option<Vec<Fields<'a>>>,
    #[serde(borrow)]
    clingen: Option<Vec<Fields<'a>>>,
    #[serde(borrow)]
    clingen_dosage_sensitivity_map: Option<Vec<Fields<'a>>>,
    #[serde(borrow)]
    decipher: Option<Vec<Fields<'a>>>,
    #[serde(borrow)]
    gnomad: Option<Vec<Fields<'a>>>,
    #[serde(borrow, rename = "gnomad-cnv")]
    gnomad_cnv: Option<Vec<Fields<'a>>>,
    #[serde(borrow)]
    one_kg: Option<Vec<Fields<'a>>>,
    #[serde(borrow)]
    mitomap: Option<Vec<Fields<'a>>>,
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase", default)]
struct Sample<'a> {
    is_empty: Option<bool>,
    #[serde(borrow)]
    genotype: Str<'a>,
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase", default)]
struct Variant<'a> {
    #[serde(borrow)]
    variant_type: Str<'a>,
    end: Value,
    #[serde(borrow)]
    transcripts: Option<Vec<Transcript<'a>>>,
    is_structural_variant: Option<bool>,
    in_low_complexity_region: Option<bool>,
    #[serde(borrow)]
    dbsnp: Option<Vec<Cow<'a, str>>>,
    #[serde(borrow)]
    regulatory_regions: Option<Vec<Regulatory<'a>>>,
    // the small-variant route: the values of the record's own allele
    #[serde(borrow)]
    gnomad: Option<Fields<'a>>,
    #[serde(borrow, rename = "gnomad-exome")]
    gnomad_exome: Option<Fields<'a>>,
    #[serde(borrow)]
    topmed: Option<Fields<'a>>,
    #[serde(borrow)]
    one_kg: Option<Fields<'a>>,
    #[serde(borrow)]
    clinvar: Option<Vec<Fields<'a>>>,
    #[serde(borrow, rename = "spliceAI")]
    splice_ai: Option<Vec<Fields<'a>>>,
    fusion_catcher: Option<Vec<Value>>,
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase", default)]
struct Regulatory<'a> {
    /// Ensembl's regulatory region ID; kept for promoters (nmd_projector 0.9.0
    /// reads the same release's promoter features by position).
    #[serde(borrow)]
    id: Str<'a>,
    #[serde(borrow, rename = "type")]
    kind: Str<'a>,
    #[serde(borrow)]
    consequence: Option<Vec<Cow<'a, str>>>,
}

#[derive(Deserialize, Default)]
#[serde(default)]
struct Conservation {
    scores: Option<Vec<Value>>,
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase", default)]
struct Transcript<'a> {
    #[serde(borrow)]
    transcript: Str<'a>,
    #[serde(borrow)]
    source: Str<'a>,
    #[serde(borrow)]
    bio_type: Str<'a>,
    #[serde(borrow)]
    gene_id: Str<'a>,
    #[serde(borrow)]
    hgnc: Str<'a>,
    #[serde(borrow)]
    consequence: Option<Vec<Cow<'a, str>>>,
    #[serde(borrow)]
    impact: Str<'a>,
    #[serde(borrow)]
    exons: Str<'a>,
    #[serde(borrow)]
    introns: Str<'a>,
    #[serde(borrow)]
    cdna_pos: Str<'a>,
    #[serde(borrow)]
    cds_pos: Str<'a>,
    #[serde(borrow)]
    protein_pos: Str<'a>,
    #[serde(borrow)]
    hgvsc: Str<'a>,
    #[serde(borrow)]
    hgvsp: Str<'a>,
    #[serde(borrow)]
    protein_id: Str<'a>,
    is_canonical: Option<bool>,
    is_mane_select: Option<bool>,
    complete_overlap: Option<bool>,
    #[serde(borrow)]
    gene_fusions: Option<Vec<Fusion<'a>>>,
    is_junction_preserving: Option<bool>,
    amino_acid_conservation: Option<Conservation>,
}

#[derive(Deserialize, Default)]
#[serde(rename_all = "camelCase", default)]
struct Fusion<'a> {
    in_frame: Option<bool>,
    #[serde(borrow)]
    hgnc: Str<'a>,
}

/// The name of a key the reader does not read, without list positions.
fn path_name(path: &serde_ignored::Path) -> String {
    use serde_ignored::Path;
    let mut parts: Vec<&str> = Vec::new();
    let mut at = path;
    loop {
        at = match at {
            Path::Root => break,
            Path::Map { parent, key } => {
                parts.push(key);
                parent
            }
            Path::Seq { parent, .. } | Path::Some { parent } | Path::NewtypeStruct { parent }
            | Path::NewtypeVariant { parent } => parent,
        };
    }
    parts.reverse();
    parts.join(".")
}

fn one_line(s: &str) -> String {
    if s.contains(['\t', '\n']) { s.replace(['\t', '\n'], " ") } else { s.to_string() }
}

/// A text field, '.' when absent or empty.
fn words(v: &Str) -> String {
    match v {
        Some(s) if !s.is_empty() => one_line(s),
        _ => EMPTY.into(),
    }
}

/// One JSON value as Python's str() writes it.
pub fn plain(v: &Value) -> String {
    match v {
        Value::Null => "None".into(),
        Value::Bool(b) => if *b { "True" } else { "False" }.into(),
        Value::Number(n) if n.is_f64() => repr(n.as_f64().unwrap_or(f64::NAN)),
        Value::Number(n) => n.to_string(),
        Value::String(s) => s.clone(),
        other => other.to_string(),
    }
}

/// A JSON value as a table field, '.' when absent or empty.
pub fn text(v: &Value) -> String {
    let s = match v {
        Value::Null => String::new(),
        Value::Bool(b) => if *b { "yes" } else { "no" }.into(),
        Value::Array(a) => a.iter().map(plain).collect::<Vec<_>>().join(","),
        other => one_line(&plain(other)),
    };
    if s.is_empty() { EMPTY.into() } else { s }
}

fn flag(v: Option<bool>) -> &'static str {
    if v.unwrap_or(false) { "yes" } else { "no" }
}

/// The other end of a breakend, from its ALT notation (t[p[, t]p], ]p]t,
/// [p[t): chromosome and position only, never the bases.
fn mate(alt: &str) -> Option<(&str, &str)> {
    let at: Vec<usize> = alt.match_indices(['[', ']']).map(|(i, _)| i).collect();
    at.windows(2).find_map(|w| {
        let (chrom, pos) = alt[w[0] + 1..w[1]].split_once(':')?;
        let ok = !chrom.is_empty() && !pos.is_empty() && pos.bytes().all(|b| b.is_ascii_digit());
        ok.then_some((chrom, pos))
    })
}

/// (people with a genotype call, people carrying the record).
fn cohort_counts(samples: &Option<Vec<Sample>>) -> (String, String) {
    let Some(samples) = samples.as_ref().filter(|s| !s.is_empty()) else {
        return (EMPTY.into(), EMPTY.into());
    };
    let (mut called, mut carrying) = (0, 0);
    for s in samples.iter().filter(|s| !s.is_empty.unwrap_or(false)) {
        let genotype = s.genotype.as_deref().unwrap_or("");
        let mut alleles = genotype.split(['/', '|']).filter(|a| !a.is_empty() && *a != ".").peekable();
        if alleles.peek().is_none() {
            continue;
        }
        called += 1;
        carrying += alleles.any(|a| a != "0") as u32;
    }
    (called.to_string(), carrying.to_string())
}

fn id_set(path: &str) -> Res<HashSet<String>> {
    Ok(read_lines(path)?.iter().map(|l| l.trim()).filter(|l| !l.is_empty()).map(|l| bare(l).to_string()).collect())
}

fn list(text: &str, none: &str) -> Option<HashSet<String>> {
    if text == none { None } else { Some(text.split(',').map(String::from).collect()) }
}

fn gene_fields(g: &Value) -> Vec<String> {
    let at = |a: &str, b: &str| text(g.get(a).and_then(|v| v.get(b)).unwrap_or(&Value::Null));
    let items = |key: &str| g.get(key).and_then(Value::as_array).map(Vec::as_slice).unwrap_or(&[]).to_vec();
    let validity: BTreeSet<String> = items("clingenGeneValidity")
        .iter()
        .map(|v| v.get("classification").map(plain).unwrap_or_default())
        .collect();
    let mims: Vec<String> = items("omim").iter().filter_map(|o| o.get("mimNumber")).filter(|v| !v.is_null())
        .map(plain).collect();
    let joined = |s: String| if s.is_empty() { EMPTY.to_string() } else { s };
    let own = |key: &str| text(g.get(key).unwrap_or(&Value::Null));
    // one-line text of a packed item: no tab, line break, ';' or '|'
    let part = |v: &Value| text(v).replace(['|', ';'], "/");
    let details: Vec<String> = items("clingenGeneValidity").iter().map(|v| ["diseaseId", "disease", "classification",
        "inheritance", "classificationDate"].iter().map(|k| part(&v[*k])).collect::<Vec<_>>().join("|")).collect();
    let mut phenotypes: Vec<String> = Vec::new();
    let mut inheritances: Vec<String> = Vec::new();
    for o in items("omim") {
        for ph in o["phenotypes"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
            let ways: Vec<String> = ph["inheritances"].as_array().map(Vec::as_slice).unwrap_or(&[]).iter()
                .map(part).collect();
            phenotypes.push([part(&ph["mimNumber"]), part(&ph["phenotype"]),
                if ways.is_empty() { EMPTY.to_string() } else { ways.join(",") }, part(&ph["mapping"])].join("|"));
            inheritances.extend(ways);
        }
    }
    vec![own("name"), own("ensemblGeneId"), own("hgncId"), own("ncbiGeneId"), at("gnomAD", "pLi"),
        at("gnomAD", "loeuf"), at("gnomAD", "misZ"), at("gnomAD", "synZ"),
        at("clingenDosageSensitivityMap", "haploinsufficiency"),
        at("clingenDosageSensitivityMap", "triplosensitivity"),
        joined(validity.into_iter().collect::<Vec<_>>().join(",")), joined(mims.join(",")), at("gnomAD", "pRec"),
        at("gnomAD", "pNull"), at("gnomAD", "transcriptId"), joined(details.join(";")), joined(phenotypes.join(";")),
        evidence::distinct(inheritances.into_iter()), at("cosmic", "roleInCancer")]
}

/// The header object of the first line, after the version and assembly checks.
fn read_header(line: &str, a: &Args) -> Res<Value> {
    let tail = ",\"positions\":[";
    if !(line.starts_with("{\"header\":") && line.ends_with(tail)) {
        return Err("first line is not a Nirvana header".into());
    }
    let mut top: Value = serde_json::from_str(&format!("{}}}", &line[..line.len() - tail.len()]))
        .map_err(|e| format!("header line: {}", e))?;
    let header = top["header"].take();
    let annotator = header["annotator"].as_str().unwrap_or("");
    if a.annotator_prefix != "any" && !annotator.starts_with(&a.annotator_prefix) {
        return Err(format!("annotator is '{}', expected it to start with '{}'", annotator, a.annotator_prefix));
    }
    let assembly = header["genomeAssembly"].as_str().unwrap_or("None");
    if assembly != a.assembly {
        return Err(format!("genome assembly is '{}', expected '{}'", assembly, a.assembly));
    }
    Ok(header)
}

pub fn run(a: Args) -> Res<()> {
    let mane = a.mane_select_ids.as_deref().map(id_set).transpose()?;
    if mane.is_none() && a.transcript_set == "mane_select" && a.source == "Ensembl" {
        return Err("Nirvana does not mark MANE Select on Ensembl entries: give --mane-select-ids, or choose \
            another --transcript-set".into());
    }
    let coding = a.protein_coding_ids.as_deref().map(id_set).transpose()?;
    if coding.as_ref().is_some_and(|c| c.is_empty()) {
        return Err(format!("{} lists no transcript", a.protein_coding_ids.unwrap_or_default()));
    }
    let biotypes = list(&a.biotypes, "all");
    let outside = list(&a.outside_consequences, "none").unwrap_or_default();
    let beside = |terms: &[Cow<str>]| !outside.is_empty() && !terms.is_empty()
        && terms.iter().all(|t| outside.contains(t.as_ref()));
    let (mut counts, mut types, mut consequences) = (Tally::default(), Tally::default(), Tally::default());
    let mut transcripts: BTreeSet<String> = BTreeSet::new();
    let mut header: Option<Value> = None;
    let mut section = String::new();
    let mut rec_out = create_gz(&format!("{}_Nirvana_Records.tsv.gz", a.stem))?;
    let mut row_out = create_gz(&format!("{}_Nirvana_Rows.tsv.gz", a.stem))?;
    let mut gene_out = create(&format!("{}_Nirvana_Genes.tsv", a.stem))?;
    let mut ev_out = create_gz(&format!("{}_Nirvana_Evidence.tsv.gz", a.stem))?;
    let mut sources = Entries::new(create_gz(&format!("{}_Nirvana_Evidence_Links.tsv.gz", a.stem))?,
        create_gz(&format!("{}_Nirvana_Evidence_Entries.tsv.gz", a.stem))?,
        evidence::Rule { min_mutual: a.min_mutual_overlap, min_inside: a.min_inside_share,
            keep_all: a.evidence_links == "all" })?;
    let mut left_out: HashMap<String, u64> = HashMap::new();
    put_str(&mut rec_out, &RECORD_COLUMNS)?;
    put_str(&mut row_out, &ROW_COLUMNS)?;
    put_str(&mut gene_out, &GENE_COLUMNS)?;
    put_str(&mut ev_out, &EVIDENCE_COLUMNS)?;
    let mut input = open(&a.json)?;
    let mut buf = String::new();
    let mut records = 0u64;
    loop {
        buf.clear();
        if input.read_line(&mut buf).map_err(|e| format!("{}: {}", a.json, e))? == 0 {
            break;
        }
        let line = buf.trim();
        if line.is_empty() {
            continue;
        }
        if header.is_none() {
            header = Some(read_header(line, &a)?);
            section = "positions".into();
            continue;
        }
        if line.starts_with(']') {
            section = line.strip_prefix("],\"").map_or("", |s| s.split('"').next().unwrap_or("")).into();
            continue;
        }
        let object = line.trim_matches(',');
        if section == "genes" {
            let g: Value = serde_json::from_str(object).map_err(|e| format!("genes section: {}", e))?;
            counts.add("genes", 1);
            for k in g.as_object().map(|o| o.keys()).into_iter().flatten().filter(|k| !GENE_KEYS.contains(&k.as_str())) {
                *left_out.entry(format!("genes.{}", k)).or_default() += 1;
            }
            put_str(&mut gene_out, &gene_fields(&g).iter().map(String::as_str).collect::<Vec<_>>())?;
            continue;
        }
        if section != "positions" {
            continue;
        }
        records += 1;
        let mut de = serde_json::Deserializer::from_str(object);
        let p: Position = serde_ignored::deserialize(&mut de, |path| *left_out.entry(path_name(&path)).or_default() += 1)
            .and_then(|p| de.end().map(|_| p))
            .map_err(|e| format!("record number {}: {}", records, e))?;
        counts.add("records", 1);
        let alts = p.alt_alleles.as_deref().unwrap_or(&[]);
        if alts.len() != 1 {
            return Err(format!("a record has {} alternate alleles; this reader needs one per record (record \
                number {})", alts.len(), records));
        }
        let mut variants = p.variants.unwrap_or_default();
        if variants.len() > 1 {
            return Err(format!("a record has {} variant entries (record number {})", variants.len(), records));
        }
        let variant = variants.pop().unwrap_or_default();
        let vtype = words(&variant.variant_type);
        let record_type = vtype.clone();
        types.add(vtype.as_str(), 1);
        let end = if p.sv_end.is_null() { text(&variant.end) } else { text(&p.sv_end) };
        let alt = alts[0].as_ref();
        let other_end = if alt.starts_with('<') { None } else { mate(alt) };
        let key = [words(&p.id), words(&p.chromosome), text(&p.position), end, vtype].join("\t");
        let all = variant.transcripts.unwrap_or_default();
        let mut coding_here = EMPTY.to_string();
        if let Some(c) = &coding {
            let n = all.iter().filter(|t| t.source.as_deref() == Some(a.source.as_str())
                && c.contains(bare(t.transcript.as_deref().unwrap_or("")))
                && !beside(t.consequence.as_deref().unwrap_or(&[]))).count();
            counts.add("records_with_protein_coding_overlap", (n > 0) as u64);
            coding_here = n.to_string();
        }
        let mut kept = 0u64;
        for t in &all {
            counts.add("transcript_entries", 1);
            if t.source.as_deref() != Some(a.source.as_str()) {
                counts.add("dropped:other_source", 1);
                continue;
            }
            if biotypes.as_ref().is_some_and(|b| !t.bio_type.as_deref().is_some_and(|x| b.contains(x))) {
                counts.add("dropped:other_biotype", 1);
                continue;
            }
            let id = t.transcript.as_deref().unwrap_or("");
            let is_mane = t.is_mane_select.unwrap_or(false) || mane.as_ref().is_some_and(|m| m.contains(bare(id)));
            if a.transcript_set == "mane_select" && !is_mane {
                counts.add("dropped:not_mane_select", 1);
                continue;
            }
            if a.transcript_set == "canonical" && !t.is_canonical.unwrap_or(false) {
                counts.add("dropped:not_canonical", 1);
                continue;
            }
            let terms = t.consequence.as_deref().unwrap_or(&[]);
            if beside(terms) {
                counts.add("dropped:beside_the_record", 1);
                continue;
            }
            let fusions = t.gene_fusions.as_deref().unwrap_or(&[]);
            let in_frame = match fusions {
                [] => EMPTY,
                f => flag(Some(f.iter().any(|x| x.in_frame.unwrap_or(false)))),
            };
            let joined = if terms.is_empty() { EMPTY.into() } else { terms.join("&") };
            let conserved = t.amino_acid_conservation.as_ref().and_then(|c| c.scores.as_ref())
                .map_or(EMPTY.to_string(), |s| text(&Value::Array(s.clone())));
            let partners = evidence::distinct(fusions.iter().filter(|x| x.in_frame.unwrap_or(false))
                .map(|x| words(&x.hgnc)));
            put_str(&mut row_out, &[&key, &words(&t.transcript), &words(&t.gene_id), &words(&t.hgnc),
                &words(&t.bio_type), &words(&t.source), &joined, &words(&t.impact), &words(&t.exons),
                &words(&t.introns), &words(&t.cdna_pos), &words(&t.cds_pos), &words(&t.protein_pos),
                &words(&t.hgvsc), &words(&t.hgvsp), &words(&t.protein_id), flag(t.is_canonical),
                flag(Some(is_mane)), flag(t.complete_overlap), &fusions.len().to_string(), in_frame,
                flag(t.is_junction_preserving), &conserved, &partners])?;
            kept += 1;
            for term in terms {
                consequences.add(term.as_ref(), 1);
            }
            if !id.is_empty() && !transcripts.contains(id) {
                transcripts.insert(id.to_string());
            }
        }
        counts.add("rows_written", kept);
        counts.add("records_with_a_row", (kept > 0) as u64);
        let filters = p.filters.as_deref().unwrap_or(&[]).join(";");
        let (called, carrying) = cohort_counts(&p.samples);
        let (mate_chrom, mate_pos) = other_end.unwrap_or((EMPTY, EMPTY));
        put_str(&mut rec_out, &[&key, &text(&p.sv_length),
            &p.ref_allele.as_deref().unwrap_or("").chars().count().to_string(), &alt.chars().count().to_string(),
            if alt.starts_with('<') && alt.ends_with('>') { alt } else { EMPTY }, &text(&p.quality),
            if filters.is_empty() { EMPTY } else { &filters }, &text(&p.ci_pos), &text(&p.ci_end),
            &words(&p.breakend_event_id), &all.len().to_string(), &kept.to_string(), mate_chrom, mate_pos, &called,
            &carrying, &coding_here])?;
        // what the data sources say about the record
        let mut listed = [0usize; 8];
        for (i, list) in [&p.clinvar, &p.clingen, &p.clingen_dosage_sensitivity_map, &p.decipher, &p.gnomad,
            &p.gnomad_cnv, &p.one_kg, &p.mitomap].into_iter().enumerate()
        {
            listed[i] = sources.add(&key, &record_type, i, list.as_deref().unwrap_or(&[]), false)?.0;
        }
        let mut same_allele = EMPTY.to_string();
        if let Some(list) = &variant.clinvar {
            let (n, own) = sources.add(&key, &record_type, 0, list, true)?;
            listed[0] += n;
            same_allele = own.to_string();
        }
        let regions = variant.regulatory_regions.as_deref().unwrap_or(&[]);
        let mut row: Vec<String> = vec![
            if variant.is_structural_variant.unwrap_or(false) { "structural_variant" } else { "small_variant" }.into(),
            words(&p.cytogenetic_band), flag(variant.in_low_complexity_region).into(),
            match variant.dbsnp.as_deref() {
                Some(ids) if !ids.is_empty() => one_line(&ids.join(",")),
                _ => EMPTY.into(),
            },
            regions.len().to_string(), evidence::tallied(regions.iter().filter_map(|r| r.kind.as_deref())),
            evidence::tallied(regions.iter().flat_map(|r| r.consequence.as_deref().unwrap_or(&[])).map(|c| c.as_ref())),
            {
                let ids: Vec<&str> = regions
                    .iter()
                    .filter(|r| r.kind.as_deref() == Some("promoter"))
                    .filter_map(|r| r.id.as_deref())
                    .collect();
                if ids.is_empty() { EMPTY.to_string() } else { one_line(&ids.join(",")) }
            }];
        for (name, column, block, columns) in [("gnomad", "gnomad_genome", &variant.gnomad, &GENOME[..]),
            ("gnomad-exome", "gnomad_exome", &variant.gnomad_exome, &GENOME[..]),
            ("topmed", "topmed", &variant.topmed, &TOPMED[..]), ("oneKg", "onekg", &variant.one_kg, &ONE_KG[..])]
        {
            row.extend(evidence::small_block(block.as_ref(), columns));
            if let Some(f) = block {
                counts.add(format!("evidence_records:{}", column), 1);
                for k in evidence::small_left_out(f).filter(|k| !columns.contains(&"coverage") || *k != "coverage") {
                    *left_out.entry(format!("variants.{}.{}", name, k)).or_default() += 1;
                }
            }
        }
        let splice = variant.splice_ai.as_deref().unwrap_or(&[]);
        counts.add("evidence_records:spliceai", !splice.is_empty() as u64);
        row.extend(evidence::spliceai(splice));
        row.extend(evidence::known_fusions(variant.fusion_catcher.as_deref().unwrap_or(&[])));
        row.push(listed[0].to_string());
        row.push(same_allele);
        row.extend(listed[1..].iter().map(usize::to_string));
        put_str(&mut ev_out, &[&key, &row.join("\t")])?;
    }
    finish_gz(ev_out)?;
    finish_gz(sources.links)?;
    finish_gz(sources.entries)?;
    finish_gz(rec_out)?;
    finish_gz(row_out)?;
    gene_out.flush().map_err(|e| e.to_string())?;
    let header = header.ok_or("empty input")?;
    let mut ids = create(&format!("{}_Transcripts.txt", a.stem))?;
    for id in &transcripts {
        writeln!(ids, "{}", id).map_err(|e| e.to_string())?;
    }
    ids.flush().map_err(|e| e.to_string())?;
    let mut out: Vec<(String, String)> = ["annotator", "genomeAssembly", "schemaVersion", "creationTime"]
        .iter().map(|n| item(&format!("header:{}", n), text(&header[*n]))).collect();
    // sample names are in the header; only their number is kept
    out.push(item("header:samples", header["samples"].as_array().map_or(0, Vec::len)));
    for s in header["dataSources"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
        out.push(item(&format!("data_source:{}", text(&s["name"])), text(&s["version"])));
    }
    let size = |s: &Option<HashSet<String>>| s.as_ref().map_or("none".to_string(), |s| s.len().to_string());
    out.extend([item("setting:source", &a.source), item("setting:transcript_set", &a.transcript_set),
        item("setting:mane_select_ids", size(&mane)), item("setting:protein_coding_ids", size(&coding)),
        item("setting:biotypes", &a.biotypes), item("setting:outside_consequences", &a.outside_consequences),
        item("setting:evidence_links", &a.evidence_links), item("setting:min_mutual_overlap", a.min_mutual_overlap),
        item("setting:min_inside_share", a.min_inside_share)]);
    out.extend(counts.rows());
    out.extend(sources.counts.rows());
    let mut unread: Vec<_> = left_out.into_iter().collect();
    unread.sort();
    out.extend(unread.into_iter().map(|(k, n)| item(&format!("left_out:{}", k), n)));
    out.push(item("transcripts_in_list", transcripts.len()));
    out.extend(types.rows().into_iter().map(|(k, v)| (format!("variant_type:{}", k), v)));
    out.extend(consequences.rows().into_iter().map(|(k, v)| (format!("consequence:{}", k), v)));
    write_items(&format!("{}_Nirvana_Reader_Counts.tsv", a.stem), &out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_other_end_of_a_breakend() {
        assert_eq!(mate("N[chr5:123["), Some(("chr5", "123")));
        assert_eq!(mate("]chrX:9]ACG"), Some(("chrX", "9")));
        assert_eq!(mate("ACGT"), None);
        assert_eq!(mate("N[HLA:A:1["), None);
    }

    #[test]
    fn people_called_and_carrying() {
        let s = |g: &str| Sample { genotype: Some(Cow::Owned(g.to_string())), ..Default::default() };
        let empty = Sample { is_empty: Some(true), ..Default::default() };
        let all = Some(vec![s("0/0"), s("0/1"), s("./."), s("1|1"), s(".|0"), empty]);
        assert_eq!(cohort_counts(&all), ("4".into(), "2".into()));
        assert_eq!(cohort_counts(&None), (".".into(), ".".into()));
    }

    #[test]
    fn json_values_as_fields() {
        assert_eq!(text(&serde_json::json!([-10, 10])), "-10,10");
        assert_eq!(text(&serde_json::json!(1e-7)), "1e-07");
        assert_eq!(text(&serde_json::json!(60.0)), "60.0");
        assert_eq!(text(&Value::Null), ".");
        assert_eq!(text(&serde_json::json!("")), ".");
    }
}
