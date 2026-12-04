//! Builds the gene gate table of the first ACMG criterion (PVS1).
//!
//! PriVA grants PVS1 only when loss of function is a disease mechanism of the
//! gene. The rules are those of PriVA's Rust code (branch
//! feature/nextflow-rust-migration at dd377a6f: pvs1_criteria, clingen_scores
//! and load_non_lof_gene_set in rust/src/acmg_step/acmg_pvs1_null_variant.rs;
//! gene_has_lof_mechanism_history in gene_mechanism_conditions.rs). Any one of
//! six sources opens the gate:
//!   hpo                a curated loss-of-function mechanism in PriVA's
//!                      condition cache, looked up as PriVA's hub does
//!                      (gene_lof_mechanism_history): the gene name resolved
//!                      to its HGNC symbol first (since privasv 0.21.0)
//!   clinvar            the gene has a pathogenic or likely pathogenic
//!                      ClinVar record at two stars or better
//!   loeuf              LOEUF (gnomAD oe_lof_upper of the transcript) below
//!                      0.35
//!   alphamissense      mean AlphaMissense score above 0.6
//!   clingen_hi         ClinGen haploinsufficiency score 3
//!   clingen_recessive  ClinGen haploinsufficiency score 30 or 40
//! A gene on PriVA's non-loss-of-function list is blocked unless it has the
//! hpo source or ClinGen score 3. One row per transcript of the annotation.
use crate::gtf::{bare, gff, quoted, transcript_line};
use crate::io::{create, open, put_str, Res};
use crate::text::{fields, float, general, item, or_empty, write_items, yes_no, Tally, EMPTY};
use clap::Args as ClapArgs;
use serde_json::Value;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub annotation: String,
    /// Transcripts with a qualifying ClinVar record, first column
    #[arg(long)]
    pub clinvar_transcripts: String,
    #[arg(long)]
    pub loeuf: String,
    #[arg(long)]
    pub alphamissense_mean: String,
    #[arg(long)]
    pub clingen_dosage: String,
    #[arg(long)]
    pub nonlof_json: String,
    #[arg(long)]
    pub hpo_cache: String,
    /// PriVA's HGNC table: the hub's symbol resolution before the condition
    /// cache is read (privasv 0.21.0)
    #[arg(long)]
    pub hgnc_table: String,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

const COLUMNS: [&str; 12] = ["transcript_id", "gene_id", "gene_name", "hpo_lof_history", "clinvar_pathogenic_gene",
    "loeuf", "mean_alphamissense", "clingen_hi_score", "non_lof_gene", "gate_sources", "non_lof_blocked",
    "lof_mechanism"];
const LOEUF_CUTOFF: f64 = 0.35;
const ALPHAMISSENSE_CUTOFF: f64 = 0.6;
/// The texts pandas reads as a missing value.
const MISSING: [&str; 19] = ["", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND",
    "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null"];

pub fn read_json(path: &str) -> Res<Value> {
    serde_json::from_reader(open(path)?).map_err(|e| format!("{}: {}", path, e))
}

/// value.get(key) of an object; an error for any other kind, as in PriVA.
fn get<'a>(v: &'a Value, key: &str) -> Res<Option<&'a Value>> {
    match v {
        Value::Object(o) => Ok(o.get(key)),
        _ => Err("a value of PriVA's JSON is not an object".into()),
    }
}

/// Whether an included condition of the gene has a curated loss-of-function
/// assertion (ClinGen's only with sufficient evidence): since privasv 0.17.0
/// the copy of PriVA's function in the hub (src/hub/conditions.rs), so that
/// privasv holds one copy of it.
#[cfg(test)]
fn gene_has_lof_mechanism_history(record: &Value) -> Res<bool> {
    Ok(crate::hub::conditions::gene_has_lof_mechanism_history(record))
}

/// The gene's loss-of-function history as PriVA's hub writes it
/// (gene_lof_mechanism_history of annotate_gene_mechanism_categories): the
/// gene name resolved to its HGNC symbol, the condition cache read by the
/// hub's reader (each gene under its cache spelling and its resolved
/// symbol), then the hub's gene_has_lof_mechanism_history (privasv 0.21.0;
/// user, 30 November 2026: "If it is, pls follow PriVA's implementation").
pub fn lof_history_of(name: &str, resolver: &crate::hub::resources::HgncResolver,
    cache: &crate::hub::resources::ConditionCache) -> bool {
    cache.gene(&resolver.resolve(name, false)).is_some_and(crate::hub::conditions::gene_has_lof_mechanism_history)
}

/// (transcript ID without version, gene ID, gene name), each once, in order.
fn transcripts_of(annotation: &str) -> Res<Vec<(String, String, String)>> {
    let (mut out, mut seen) = (Vec::new(), HashSet::new());
    let last = |s: &str| bare(s.rsplit(':').next().unwrap_or(s)).to_string();
    for line in open(annotation)?.lines() {
        let line = line.map_err(|e| format!("{}: {}", annotation, e))?;
        if line.starts_with('#') {
            continue;
        }
        let f = fields(&line);
        let Some(a) = transcript_line(&f) else { continue };
        let row = if let Some(id) = quoted(a, "transcript_id") {
            (bare(id).to_string(), quoted(a, "gene_id").map(bare).unwrap_or("").to_string(),
                quoted(a, "gene_name").unwrap_or("").to_string())
        } else if let Some(id) = gff(a, "ID") {
            (last(id), gff(a, "Parent").map(last).unwrap_or_default(), gff(a, "gene_name").unwrap_or("").to_string())
        } else {
            continue;
        };
        if seen.insert(row.clone()) {
            out.push(row);
        }
    }
    Ok(out)
}

/// Two named columns of a tab-separated file, row by row.
fn two_columns(path: &str, names: [&str; 2], mut each: impl FnMut(&str, &str)) -> Res<()> {
    let mut r = csv::ReaderBuilder::new().delimiter(b'\t').flexible(true).from_reader(open(path)?);
    let header = r.headers().map_err(|e| format!("{}: {}", path, e))?.clone();
    let at = |n: &str| header.iter().position(|h| h == n).ok_or(format!("{} lacks column '{}'", path, n));
    let (x, y) = (at(names[0])?, at(names[1])?);
    for row in r.records() {
        let row = row.map_err(|e| format!("{}: {}", path, e))?;
        if let (Some(a), Some(b)) = (row.get(x), row.get(y)) {
            each(a, b);
        }
    }
    Ok(())
}

/// ClinGen haploinsufficiency scores by gene symbol. As in PriVA, missing
/// scores are left out, and one score that is not a number leaves every gene
/// without a score.
fn clingen_scores(path: &str) -> Res<HashMap<String, i64>> {
    let (mut scores, mut odd) = (HashMap::new(), 0);
    two_columns(path, ["#Gene Symbol", "Haploinsufficiency Score"], |symbol, score| {
        if MISSING.contains(&symbol) || MISSING.contains(&score) {
            return;
        }
        match float(score) {
            Some(x) if x.is_finite() => {
                scores.insert(symbol.to_string(), x.trunc() as i64);
            }
            _ => odd += 1,
        }
    })?;
    if odd > 0 {
        eprintln!("{} ClinGen scores are not numbers: as in PriVA, no gene gets a score", odd);
        scores.clear();
    }
    Ok(scores)
}

/// The symbols of PriVA's non-loss-of-function genes.
fn load_non_lof_gene_set(path: &str) -> Res<HashSet<String>> {
    let v = read_json(path)?;
    let genes = v.as_object().ok_or("the non-LoF mechanism JSON is not an object")?;
    let mut symbols = HashSet::new();
    for entry in genes.values() {
        match get(entry, "symbol")? {
            Some(Value::String(s)) if !s.is_empty() => {
                symbols.insert(s.clone());
            }
            None | Some(Value::Null) | Some(Value::String(_)) => {}
            Some(_) => return Err("a non-LoF mechanism symbol is not text".into()),
        }
    }
    Ok(symbols)
}

pub fn run(a: Args) -> Res<()> {
    let transcripts = transcripts_of(&a.annotation)?;
    let gene_of: HashMap<&str, &str> = transcripts.iter().map(|(t, g, _)| (t.as_str(), g.as_str())).collect();
    let mut clinvar_tx: HashSet<String> = HashSet::new();
    for line in open(&a.clinvar_transcripts)?.lines() {
        let line = line.map_err(|e| format!("{}: {}", a.clinvar_transcripts, e))?;
        if !line.trim().is_empty() {
            clinvar_tx.insert(bare(line.split('\t').next().unwrap_or("").trim()).to_string());
        }
    }
    let clinvar_genes: HashSet<&str> = clinvar_tx.iter().filter_map(|t| gene_of.get(t.as_str()).copied()).collect();
    let mut loeuf: HashMap<String, f64> = HashMap::new();
    two_columns(&a.loeuf, ["transcript", "oe_lof_upper"], |t, x| {
        if let Some(x) = float(x) {
            loeuf.insert(bare(t).to_string(), x);
        }
    })?;
    // PriVA maps the mean score from the transcript to its gene
    let mut am_gene: HashMap<&str, f64> = HashMap::new();
    two_columns(&a.alphamissense_mean, ["transcript", "mean_am_pathogenicity"], |t, x| {
        if let (Some(g), Some(x)) = (gene_of.get(bare(t)).filter(|g| !g.is_empty()), float(x)) {
            am_gene.insert(g, x);
        }
    })?;
    let clingen = clingen_scores(&a.clingen_dosage)?;
    let non_lof = load_non_lof_gene_set(&a.nonlof_json)?;
    let resolver = crate::hub::resources::HgncResolver::load(&a.hgnc_table)?;
    let cache = crate::hub::resources::ConditionCache::read(&a.hpo_cache, &resolver)?;
    let mut hpo: HashMap<&str, bool> = HashMap::new();
    for (_, _, name) in &transcripts {
        if !hpo.contains_key(name.as_str()) {
            hpo.insert(name.as_str(), lof_history_of(name, &resolver, &cache));
        }
    }

    let mut counts = Tally::default();
    for n in ["transcripts", "lof_mechanism", "non_lof_blocked"] {
        counts.add(n, 0);
    }
    let mut genes_open: HashSet<&str> = HashSet::new();
    let mut w = create(&a.out)?;
    put_str(&mut w, &COLUMNS)?;
    for (tid, gene, name) in &transcripts {
        let value = loeuf.get(tid.as_str()).copied();
        let am = am_gene.get(gene.as_str()).copied();
        let score = clingen.get(name.as_str()).copied();
        let curated = hpo.get(name.as_str()).copied().unwrap_or(false);
        let sources: Vec<&str> = [("hpo", curated), ("clinvar", clinvar_genes.contains(gene.as_str())),
            ("loeuf", value.is_some_and(|x| x < LOEUF_CUTOFF)),
            ("alphamissense", am.is_some_and(|x| x > ALPHAMISSENSE_CUTOFF)), ("clingen_hi", score == Some(3)),
            ("clingen_recessive", matches!(score, Some(30 | 40)))]
            .into_iter().filter(|(_, on)| *on).map(|(n, _)| n).collect();
        let listed = non_lof.contains(name.as_str());
        let blocked = listed && !curated && score != Some(3);
        let is_open = !sources.is_empty() && !blocked;
        let joined = sources.join(",");
        put_str(&mut w, &[tid, or_empty(gene), or_empty(name), yes_no(curated), yes_no(sources.contains(&"clinvar")),
            &value.map_or(EMPTY.into(), |x| general(x, 6)), &am.map_or(EMPTY.into(), |x| general(x, 6)),
            &score.map_or(EMPTY.into(), |s| s.to_string()), yes_no(listed), or_empty(&joined), yes_no(blocked),
            yes_no(is_open)])?;
        counts.add("transcripts", 1);
        counts.add("lof_mechanism", is_open as u64);
        counts.add("non_lof_blocked", blocked as u64);
        for s in &sources {
            counts.add(format!("source:{}", s), 1);
        }
        if is_open {
            genes_open.insert(gene);
        }
    }
    w.flush().map_err(|e| e.to_string())?;
    let mut items = counts.rows();
    let genes: HashSet<&str> = transcripts.iter().map(|(_, g, _)| g.as_str()).collect();
    items.extend([item("genes_in_annotation", genes.len()), item("genes_with_open_gate", genes_open.len()),
        item("clinvar_transcripts_read", clinvar_tx.len()), item("clinvar_transcripts_not_in_annotation",
            clinvar_tx.iter().filter(|t| !gene_of.contains_key(t.as_str())).count()),
        item("clinvar_pathogenic_genes", clinvar_genes.len()), item("hpo_genes_with_lof_history", hpo.values().filter(|h| **h).count()),
        item("non_lof_gene_symbols", non_lof.len()), item("clingen_genes_with_a_score", clingen.len())]);
    write_items(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn gene(scope: &str, source: &str, confidence: &str, basis: &str) -> Value {
        json!({"conditions": {"c": {"priva_scope": {"decision": scope}, "pathogenic_mechanisms": {"LOF": {"evidence":
            [{"assertion_basis": basis, "source": source, "mechanism_confidence": confidence}]}}}}})
    }

    #[test]
    fn loss_of_function_history() {
        let has = |g: Value| gene_has_lof_mechanism_history(&g).unwrap();
        assert!(has(gene("include", "GenCC", "", "curated")));
        assert!(has(gene("include", "ClinGen_haploinsufficiency", "sufficient_evidence", "curated")));
        assert!(!has(gene("include", "ClinGen_haploinsufficiency", "some_evidence", "curated")));
        assert!(!has(gene("review", "GenCC", "", "curated")));
        assert!(!has(gene("include", "GenCC", "", "inferred")));
        assert!(!has(json!({"conditions": null})));
        // the hub's copy reads a malformed condition as missing
        assert!(!has(json!({"conditions": {"c": 3}})));
    }

    #[test]
    fn history_by_the_hubs_resolved_symbol() {
        // a gene named by its previous symbol finds its history, as in PriVA's hub
        let resolver = crate::hub::resources::HgncResolver::parse("hgnc_id\tsymbol\tprev_symbol\nHGNC:1\tNEWNAME\tOLDNAME\n");
        let dir = std::env::temp_dir().join(format!("privasv_gate_hgnc_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("cache.json");
        let g = gene("include", "GenCC", "", "curated");
        std::fs::write(&path, json!({"_meta": {"schema_version": "1.2"}, "genes": {"NEWNAME": g, "OTHER": {}}}).to_string())
            .unwrap();
        let cache = crate::hub::resources::ConditionCache::read(path.to_str().unwrap(), &resolver).unwrap();
        assert!(lof_history_of("OLDNAME", &resolver, &cache) && lof_history_of("NEWNAME", &resolver, &cache));
        assert!(!lof_history_of("OTHER", &resolver, &cache) && !lof_history_of("MISSING", &resolver, &cache));
        std::fs::remove_dir_all(&dir).ok();
    }
}
