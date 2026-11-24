//! Judges every domain label of the span table with PriVA's second check.
//!
//! PriVA's PVS1 step calls a domain functional when it is on the intolerant
//! list or, failing that, when this second check says so. The rules are
//! PriVA's own Rust code (rust/src/protein_domain_mapping.rs, branch
//! feature/nextflow-rust-migration at dd377a6f: normalize_vep_to_interpro,
//! query_interpro_entry_vep_anno, interpret_functionality,
//! is_functional_domain), with the reason of each answer added. One row per
//! distinct 'source:domain ID' label.
//!
//! Inputs from PriVA's data/InterPro folder: InterPro_domain_norm_map.json
//! (source and ID translation), curated_InterPro_func_domains.tsv.gz (InterPro
//! entry to yes or no), and the InterPro entries of the member databases as
//! lines of "priva cache-export interpro_mapping_pickle".
//!
//! Judgement values, as in PriVA: functional ("Functional"), unknown
//! ("Unknown": InterPro entries found, none functional), missing (PriVA
//! returns NaN: no entry and not a predicted feature).
use crate::io::{create_gz, finish_gz, open, put_str, Res};
use crate::join::Table;
use crate::priva_cache::{self, Py};
use crate::text::{item, or_empty, write_items, Tally};
use clap::Args as ClapArgs;
use regex::Regex;
use serde_json::Value;
use std::collections::{BTreeSet, HashMap};

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub spans: String,
    /// InterPro_domain_norm_map.json
    #[arg(long)]
    pub norm_map: String,
    /// Lines of "priva cache-export interpro_mapping_pickle" ('-': standard input)
    #[arg(long)]
    pub interpro_lines: String,
    /// curated_InterPro_func_domains.tsv.gz
    #[arg(long)]
    pub curated: String,
    /// Judgement table to write (.tsv.gz)
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

/// The domains VEP predicts itself that count as functional (low complexity,
/// its fourth, does not).
const FUNCTIONAL_PREDICTED_DOMAINS: &[&str] =
    &["Cleavage_site_(Signalp)", "Coiled-coils_(Ncoils)", "Transmembrane_helices"];
const FUNCTIONAL_PROCESSES: &[&str] = & ["catalysis", "transport", "signaling", "regulation", "biosynthetic",
    "metabolic", "synthesis", "activity", "binding", "interaction", "transcription", "replication", "repair",
    "modification"];
const FUNCTIONAL_KEYWORDS: &[&str] = &["enzyme", "activity", "binding", "receptor", "kinase", "transferase",
    "hydrolase", "isomerase", "ligase", "lyase", "reductase", "oxidase", "synthase", "synthetase", "phosphatase",
    "channel", "transporter", "carrier", "permease", "catalytic", "regulatory", "effector", "interaction",
    "recognition", "transcription", "replication", "repair", "modification", "inhibitor", "activator", "homeobox",
    "helix-loop-helix", "zinc finger", "zn finger", "sh2", "sh3", "wd40", "ankyrin", "bzip", "bromodomain",
    "chromodomain", "active site", "binding site", "catalytic site", "substrate", "ligand"];
/// The name ends with the text.
const FUNCTIONAL_SUFFIXES: &[&str] = &["ase", "_dom", "domain", "motif", "finger", "box"];
/// The text anywhere in the name.
const FUNCTIONAL_PATTERNS: &[&str] =
    &["active_site", "binding_site", "catalytic_site", "dna-binding", "rna-binding", "protein-binding"];

type Key = (String, String);

/// PriVA's domain name translation: source names and accession rules.
pub struct Normalizer {
    /// source to its InterPro database name (None: listed without one)
    names: HashMap<String, Option<String>>,
    rules: serde_json::Map<String, Value>,
    patterns: HashMap<String, Regex>,
}

impl Normalizer {
    fn from_json(text: &str) -> Res<Normalizer> {
        let mut v: Value = serde_json::from_str(text).map_err(|e| format!("domain name map: {}", e))?;
        let lacks = |what: &str| format!("the domain name map lacks {}", what);
        let Value::Object(names) = v["database_name_mappings"]["vep_to_interpro"].take() else {
            return Err(lacks("database_name_mappings/vep_to_interpro"));
        };
        let Value::Object(rules) = v["accession_id_normalization"]["vep_to_interpro_key"].take() else {
            return Err(lacks("accession_id_normalization/vep_to_interpro_key"));
        };
        let mut patterns = HashMap::new();
        for (source, rule) in &rules {
            if let Some(p) = rule.get("pattern").and_then(Value::as_str).filter(|p| !p.is_empty()) {
                // as Python's re.match: from the start of the text
                let r = Regex::new(&format!("^(?:{})", p)).map_err(|e| format!("pattern of {}: {}", source, e))?;
                patterns.insert(source.clone(), r);
            }
        }
        let names = names.into_iter().map(|(k, v)| (k, v.as_str().filter(|s| !s.is_empty()).map(String::from))).collect();
        Ok(Normalizer { names, rules, patterns })
    }

    /// The InterPro database name and accession for a source and its ID, or
    /// None (PriVA's normalize_vep_to_interpro).
    fn normalize(&self, database: &str, accession: &str) -> Res<Option<Key>> {
        let Some(Some(mapped)) = self.names.get(database) else { return Ok(None) };
        let (key, rule) = match self.rules.get(database) {
            Some(r) => (database, r),
            None => ("__default__", self.rules.get("__default__").ok_or("the domain name map has no __default__ rule")?),
        };
        let word = |name: &str| rule.get(name).and_then(Value::as_str);
        let mut out = accession.to_string();
        match word("rule_type") {
            Some("regex_capture") => {
                let group = match rule.get("group") {
                    None => 1,
                    Some(g) => g.as_u64().ok_or(format!("the group of {} is not a number", key))? as usize,
                };
                if let Some(pattern) = self.patterns.get(key) {
                    let Some(found) = pattern.captures(accession).filter(|c| c.len() > group) else { return Ok(None) };
                    out = found.get(group).map_or(String::new(), |m| m.as_str().to_string());
                }
            }
            Some("prefix_add") => out = format!("{}{}", word("prefix").unwrap_or(""), accession),
            Some("prefix_check") => {
                let prefix = word("prefix").unwrap_or("");
                if !accession.starts_with(prefix) && word("action_if_missing") == Some("prepend") {
                    out = format!("{}{}", prefix, accession);
                }
            }
            _ => {}
        }
        Ok(if out.is_empty() { None } else { Some((mapped.clone(), out)) })
    }

    /// The InterPro keys of one label (several when it holds '&').
    fn keys(&self, label: &str) -> Res<BTreeSet<Key>> {
        let mut keys = BTreeSet::new();
        for part in label.split('&') {
            if let Some((database, accession)) = part.split_once(':') {
                keys.extend(self.normalize(database, accession)?);
            }
        }
        Ok(keys)
    }
}

/// One InterPro entry, as far as the rules read it.
struct Entry {
    id: String,
    kind: String,
    short_name: String,
    full_name: String,
    /// (category, description) of each GO term written as a list of three or
    /// more; a term written as a tuple never counts in PriVA.
    go_terms: Vec<(Option<String>, Option<String>)>,
}

impl Entry {
    fn from_cache(v: &Py) -> Res<Entry> {
        let Py::Tuple(f) = v else { return Err("Invalid entry data format".into()) };
        let word = |i: usize| f.get(i).and_then(Py::text).map(String::from).ok_or("Invalid entry data format");
        if f.len() < 5 {
            return Err("Invalid entry data format".into());
        }
        let go_terms = match &f[4] {
            Py::List(terms) => terms.iter().filter_map(|t| match t {
                Py::List(t) if t.len() >= 3 => Some((t[1].text().map(String::from), t[2].text().map(String::from))),
                _ => None,
            }).collect(),
            _ => Vec::new(),
        };
        Ok(Entry { id: word(0)?, kind: word(1)?, short_name: word(2)?, full_name: word(3)?, go_terms })
    }

    /// PriVA's is_functional_domain, with the rule that decided: the curated
    /// status when the entry has one, else the GO terms, then the name, then
    /// the entry type.
    fn is_functional(&self, curated: &HashMap<String, String>) -> Res<(bool, &'static str)> {
        if let Some(status) = curated.get(&self.id) {
            return Ok(if status == "yes" { (true, "curated_yes") } else { (false, "curated_no") });
        }
        for (category, description) in &self.go_terms {
            if category.as_deref() == Some("molecular_function") {
                return Ok((true, "go_term"));
            }
            if category.as_deref() == Some("biological_process") {
                let d = description.as_ref().ok_or("a GO description is not text")?.to_lowercase();
                if FUNCTIONAL_PROCESSES.iter().any(|p| d.contains(p)) {
                    return Ok((true, "go_term"));
                }
            }
        }
        let name = format!("{} {}", self.short_name, self.full_name).to_lowercase();
        if FUNCTIONAL_KEYWORDS.iter().any(|k| name.contains(k))
            || FUNCTIONAL_SUFFIXES.iter().any(|s| name.ends_with(s))
            || FUNCTIONAL_PATTERNS.iter().any(|p| name.contains(p)) {
            return Ok((true, "name"));
        }
        if matches!(self.kind.as_str(), "Active_site" | "Binding_site" | "Conserved_site" | "PTM") {
            return Ok((true, "entry_type"));
        }
        Ok((false, "no_evidence"))
    }
}

/// PriVA's interpret_functionality for one label: judgement, reason, and the
/// InterPro entries considered.
fn judge(label: &str, names: &Normalizer, mapping: &HashMap<Key, Vec<Entry>>, curated: &HashMap<String, String>)
    -> Res<(&'static str, &'static str, String)> {
    fn source(part: &str) -> &str {
        part.split(':').next().unwrap_or("")
    }
    let entries: Vec<&Entry> = names.keys(label)?.iter().filter_map(|k| mapping.get(k)).flatten().collect();
    let ids = entries.iter().map(|e| e.id.as_str()).collect::<Vec<_>>().join(";");
    if label.split('&').any(|p| FUNCTIONAL_PREDICTED_DOMAINS.contains(&source(p))) {
        return Ok(("functional", "predicted_feature", ids));
    }
    let mut first = None;
    for e in &entries {
        let (answer, reason) = e.is_functional(curated)?;
        if answer {
            return Ok(("functional", reason, ids));
        }
        first.get_or_insert(reason);
    }
    Ok(match first {
        Some(reason) => ("unknown", reason, ids),
        None if label.split('&').all(|p| p.contains(':') && !names.names.contains_key(source(p))) =>
            ("missing", "source_not_mapped", String::new()),
        None => ("missing", "no_interpro_entry", String::new()),
    })
}

/// InterPro entry (column 1) to its curated status (column 9).
fn read_curated(path: &str) -> Res<HashMap<String, String>> {
    let mut m = HashMap::new();
    let mut r = csv::ReaderBuilder::new().delimiter(b'\t').has_headers(false).flexible(true).from_reader(open(path)?);
    for row in r.records() {
        let row = row.map_err(|e| format!("{}: {}", path, e))?;
        let (Some(id), Some(status)) = (row.get(0), row.get(8)) else {
            return Err(format!("{}: a row has {} fields; the ID and the status are fields 1 and 9", path, row.len()));
        };
        m.insert(id.to_string(), status.to_string());
    }
    Ok(m)
}

pub fn run(a: Args) -> Res<()> {
    let text = std::fs::read_to_string(&a.norm_map).map_err(|e| format!("{}: {}", a.norm_map, e))?;
    let names = Normalizer::from_json(&text)?;
    let curated = read_curated(&a.curated)?;
    let mut labels: BTreeSet<String> = BTreeSet::new();
    let mut t = Table::open(&a.spans, &["source", "domain_id"])?;
    let (s, d) = (t.col("source"), t.col("domain_id"));
    while let Some(f) = t.next()? {
        labels.insert(format!("{}:{}", f[s], f[d]));
    }
    // only the entries the labels ask for are held
    let mut wanted: BTreeSet<Key> = BTreeSet::new();
    for l in &labels {
        wanted.extend(names.keys(l)?);
    }
    let mut mapping: HashMap<Key, Vec<Entry>> = HashMap::new();
    let keys = priva_cache::read(&a.interpro_lines, |key, value| {
        let Py::Tuple(k) = &key else { return Err("an InterPro key is not a tuple".into()) };
        let (Some(database), Some(accession)) = (k.first().and_then(Py::text), k.get(1).and_then(Py::text)) else {
            return Err("an InterPro key is not two texts".into());
        };
        let key = (database.to_string(), accession.to_string());
        if wanted.contains(&key) {
            let Py::List(entries) = &value else { return Err("InterPro entries are not a list".into()) };
            mapping.insert(key, entries.iter().map(Entry::from_cache).collect::<Res<_>>()?);
        }
        Ok(())
    })?;
    let mut counts = Tally::default();
    let mut w = create_gz(&a.out)?;
    put_str(&mut w, &["label", "judgement", "reason", "interpro_entries"])?;
    for l in &labels {
        let (judgement, reason, ids) = judge(l, &names, &mapping, &curated)?;
        put_str(&mut w, &[l, judgement, reason, or_empty(&ids)])?;
        counts.add(format!("{}:{}", judgement, reason), 1);
    }
    finish_gz(w)?;
    let mut items = vec![item("labels", labels.len())];
    items.extend(counts.rows());
    items.push(item("interpro_mapping_keys", keys));
    items.push(item("curated_entries", curated.len()));
    write_items(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entry(id: &str, kind: &str, short: &str, full: &str, go_terms: Vec<(Option<String>, Option<String>)>) -> Entry {
        Entry { id: id.into(), kind: kind.into(), short_name: short.into(), full_name: full.into(), go_terms }
    }

    #[test]
    fn functional_rules_apply_in_priva_s_order() {
        let curated: HashMap<String, String> =
            [("IPR1", "yes"), ("IPR2", "no")].map(|(a, b)| (a.to_string(), b.to_string())).into();
        let go = |c: &str, d: &str| vec![(Some(c.to_string()), Some(d.to_string()))];
        for (e, want) in [
            (entry("IPR1", "Family", "x", "y", vec![]), (true, "curated_yes")),
            (entry("IPR2", "Active_site", "kinase", "kinase", vec![]), (false, "curated_no")),
            (entry("IPR3", "Family", "x", "y", go("molecular_function", "z")), (true, "go_term")),
            (entry("IPR3", "Family", "x", "y", go("biological_process", "DNA Repair")), (true, "go_term")),
            (entry("IPR3", "Family", "x", "y", go("cellular_component", "DNA repair")), (false, "no_evidence")),
            (entry("IPR3", "Family", "Zinc finger", "y", vec![]), (true, "name")),
            (entry("IPR3", "Family", "x", "unknown_dom", vec![]), (true, "name")),
            (entry("IPR3", "PTM", "x", "y", vec![]), (true, "entry_type")),
            (entry("IPR3", "Family", "x", "y", vec![]), (false, "no_evidence")),
        ] {
            assert_eq!(e.is_functional(&curated).unwrap(), want);
        }
    }

    #[test]
    fn accessions_are_translated_by_the_rules() {
        let map = r#"{"database_name_mappings": {"vep_to_interpro": {"PANTHER": "PANTHER", "Gene3D": "CATHGENE3D",
            "Pfam": "PFAM", "SMART": "SMART", "Nowhere": null}}, "accession_id_normalization": {"vep_to_interpro_key": {
            "PANTHER": {"rule_type": "regex_capture", "pattern": "(PTHR\\d+)", "group": 1},
            "Gene3D": {"rule_type": "prefix_check", "prefix": "G3DSA:", "action_if_missing": "prepend"},
            "SMART": {"rule_type": "prefix_add", "prefix": "SM"}, "__default__": {"rule_type": "direct"}}}}"#;
        let n = Normalizer::from_json(map).unwrap();
        let key = |d: &str, a: &str| n.normalize(d, a).unwrap().map(|(x, y)| format!("{} {}", x, y));
        assert_eq!(key("PANTHER", "PTHR123:SF4").as_deref(), Some("PANTHER PTHR123"));
        assert_eq!(key("PANTHER", "XPTHR123"), None);
        assert_eq!(key("Gene3D", "1.10.10.10").as_deref(), Some("CATHGENE3D G3DSA:1.10.10.10"));
        assert_eq!(key("Gene3D", "G3DSA:1.10").as_deref(), Some("CATHGENE3D G3DSA:1.10"));
        assert_eq!(key("SMART", "00001").as_deref(), Some("SMART SM00001"));
        assert_eq!(key("Pfam", "PF00001").as_deref(), Some("PFAM PF00001"));
        assert_eq!(key("Nowhere", "X1"), None);
        assert_eq!(key("Unlisted", "X1"), None);
        assert_eq!(key("Pfam", ""), None);
    }
}
