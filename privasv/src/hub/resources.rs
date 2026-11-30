//! Copied from PriVA `rust/src/acmg_step/gene_mechanism_resources.rs` (branch
//! feature/nextflow-rust-migration at 8839dba), itself converted from
//! `scripts/gene_mechanism_resources.py`: the hub's gene-level resources, as the
//! ACMG step builds them (`use_hgnc_package=False`): `_LocalHgncResolver`, the
//! hub's `resolve_symbol`, `_load_condition_cache`, `_load_clingen` and
//! `_load_loeuf`, with PriVA's own files (PriVA `data/`: the HGNC table, the
//! hg19 ClinGen dosage table, the LOEUF table and the condition cache).
use super::common::{clean_json, clean_text, safe_float, safe_int, split_multi,
    HPO_CONDITION_MECHANISM_SCHEMA_VERSION, LOOKUP_FIELD_PRIORITY};
use crate::io::{open, Res};
use serde::de::{Deserializer, MapAccess, Visitor};
use serde::Deserialize;
use serde_json::Value;
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, Read};

/// A dict in Python's insertion order: a key keeps its first place.
#[derive(Clone, Debug, Default)]
pub struct OrderedMap<V> {
    entries: Vec<(String, V)>,
    places: HashMap<String, usize>,
}

impl<V> OrderedMap<V> {
    /// `d[key] = value`.
    pub fn insert(&mut self, key: String, value: V) {
        match self.places.get(&key) {
            Some(place) => self.entries[*place].1 = value,
            None => {
                self.places.insert(key.clone(), self.entries.len());
                self.entries.push((key, value));
            }
        }
    }
    /// `d.setdefault(key, value)`.
    pub fn set_default(&mut self, key: String, value: V) {
        if !self.places.contains_key(&key) {
            self.places.insert(key.clone(), self.entries.len());
            self.entries.push((key, value));
        }
    }
    pub fn get(&self, key: &str) -> Option<&V> {
        self.places.get(key).map(|p| &self.entries[*p].1)
    }
    pub fn contains_key(&self, key: &str) -> bool {
        self.places.contains_key(key)
    }
    pub fn entries(&self) -> &[(String, V)] {
        &self.entries
    }
}

// ----------------------------------------------------------------------------- the resolver

/// `_LocalHgncResolver`: the local HGNC table, looked up by symbol, HGNC id,
/// Ensembl and Entrez ids, previous and alias symbols, RefSeq, UniProt and MANE
/// ids, best field first.
#[derive(Clone, Debug, Default)]
pub struct HgncResolver {
    lookup: HashMap<String, Vec<(u8, u32)>>,
    symbols: Vec<String>,
}

impl HgncResolver {
    pub fn load(path: &str) -> Res<HgncResolver> {
        let mut text = String::new();
        open(path)?.read_to_string(&mut text).map_err(|e| format!("{}: {}", path, e))?;
        Ok(Self::parse(&text))
    }

    pub fn parse(text: &str) -> HgncResolver {
        let mut resolver = HgncResolver::default();
        let mut lines = text.split('\n');
        let Some(header) = lines.next().filter(|l| !l.is_empty()) else { return resolver };
        let names: Vec<&str> = header.trim_end_matches('\r').split('\t').collect();
        // `dict(zip(fieldnames, row))`: a repeated name takes its last column
        let column = |name: &str| names.iter().rposition(|c| *c == name);
        let fields: Vec<(u8, usize)> = LOOKUP_FIELD_PRIORITY.iter().enumerate()
            .filter_map(|(priority, name)| column(name).map(|place| (priority as u8, place))).collect();
        let symbol_column = column("symbol");
        for line in lines {
            let line = line.trim_end_matches('\r');
            if line.is_empty() {
                continue;
            }
            let values: Vec<&str> = line.split('\t').collect();
            let row = resolver.symbols.len() as u32;
            for (priority, place) in &fields {
                for value in split_multi(&clean_text(values.get(*place).copied().unwrap_or(""))) {
                    let key = clean_text(&value).to_uppercase();
                    if !key.is_empty() {
                        resolver.lookup.entry(key).or_default().push((*priority, row));
                    }
                }
            }
            resolver.symbols.push(symbol_column.and_then(|p| values.get(p)).map_or(String::new(), |s| s.to_string()));
        }
        resolver
    }

    /// `resolve(query, warn_ambiguous=...)`: the one symbol of the rows that
    /// hold the query in their best field; the cleaned query itself when nothing
    /// matches or those rows name more than one symbol.
    pub fn resolve(&self, query: &str, warn_ambiguous: bool) -> String {
        let cleaned = clean_text(query);
        if cleaned.is_empty() {
            return cleaned;
        }
        let Some(matches) = self.lookup.get(&cleaned.to_uppercase()) else { return cleaned };
        let best = matches.iter().map(|(p, _)| *p).min().unwrap_or(0);
        let mut symbols: Vec<&str> = matches.iter().filter(|(p, _)| *p == best)
            .map(|(_, row)| self.symbols[*row as usize].as_str()).filter(|s| !s.is_empty()).collect();
        symbols.sort_unstable();
        symbols.dedup();
        match symbols.as_slice() {
            [] => cleaned,
            [symbol] => (*symbol).to_owned(),
            _ => {
                if warn_ambiguous {
                    eprintln!("WARNING:resolve:Ambiguous HGNC query {} resolves to {}; keeping input symbol", cleaned,
                        symbols.join(","));
                }
                cleaned
            }
        }
    }
}

// ------------------------------------------------------------------------- the condition cache

/// The genes object of the cache in the file's order (privasv's JSON maps are
/// sorted by key; PriVA's `_load_condition_cache` sees the file's order, which
/// decides which gene a resolved symbol points to when two share it).
struct OrderedGenes(Vec<(String, Value)>);

impl<'de> Deserialize<'de> for OrderedGenes {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = OrderedGenes;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("the condition cache's genes object")
            }
            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<OrderedGenes, A::Error> {
                let mut genes = Vec::new();
                while let Some((key, value)) = map.next_entry::<String, Value>()? {
                    genes.push((key, value));
                }
                Ok(OrderedGenes(genes))
            }
        }
        deserializer.deserialize_map(V)
    }
}

#[derive(Deserialize)]
struct CacheFile {
    #[serde(rename = "_meta")]
    meta: Option<Value>,
    genes: Option<OrderedGenes>,
}

/// The integrated condition cache as `_load_condition_cache` keeps it: the
/// genes and each symbol's gene, under its cache spelling and its resolved symbol.
#[derive(Debug, Default)]
pub struct ConditionCache {
    pub genes: Vec<(String, Value)>,
    by_symbol: OrderedMap<usize>,
}

impl ConditionCache {
    /// `condition_records.get(symbol, {})`: `None` stands for the empty dict.
    pub fn gene(&self, symbol: &str) -> Option<&Value> {
        self.by_symbol.get(symbol).map(|i| &self.genes[*i].1)
    }

    pub fn read(path: &str, resolver: &HgncResolver) -> Res<ConditionCache> {
        let file: CacheFile = serde_json::from_reader(open(path)?).map_err(|e| format!("{}: {}", path, e))?;
        let Some(meta) = file.meta.filter(|m| m.is_object()) else {
            return Err(format!("{} is missing object _meta", path));
        };
        let version = clean_json(meta.get("schema_version"));
        if version != HPO_CONDITION_MECHANISM_SCHEMA_VERSION {
            return Err(format!("Unsupported condition cache schema '{}'; expected '{}'", version,
                HPO_CONDITION_MECHANISM_SCHEMA_VERSION));
        }
        let Some(OrderedGenes(genes)) = file.genes else { return Err(format!("{} is missing object genes", path)) };
        let mut cache = ConditionCache::default();
        for (cache_symbol, gene) in genes {
            if !gene.is_object() {
                return Err(format!("Condition cache gene '{}' must be an object", cache_symbol));
            }
            let symbol = clean_text(&cache_symbol);
            let index = cache.genes.len();
            cache.genes.push((cache_symbol, gene));
            if symbol.is_empty() {
                continue;
            }
            let resolved = resolver.resolve(&symbol, false);
            cache.by_symbol.insert(symbol, index);
            if !resolved.is_empty() {
                cache.by_symbol.set_default(resolved, index);
            }
        }
        Ok(cache)
    }
}

// ------------------------------------------------------------------------ ClinGen and LOEUF

/// pandas' default missing-value spellings (`keep_default_na`).
const PANDAS_NA: [&str; 19] = ["", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND",
    "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null"];

/// A tab-separated table read as `pd.read_csv(sep="\t", dtype=str)` reads it,
/// missing values as "" (`.fillna("")`).
fn read_text_table(path: &str) -> Res<(Vec<String>, Vec<Vec<String>>)> {
    let reader: Box<dyn BufRead> = open(path)?;
    let mut r = csv::ReaderBuilder::new().delimiter(b'\t').flexible(true).has_headers(true).from_reader(reader);
    let header: Vec<String> = r.headers().map_err(|e| format!("{}: {}", path, e))?.iter().map(String::from).collect();
    let mut rows = Vec::new();
    for record in r.records() {
        let record = record.map_err(|e| format!("{}: {}", path, e))?;
        rows.push(record.iter().map(|c| if PANDAS_NA.contains(&c) { String::new() } else { c.to_string() }).collect());
    }
    Ok((header, rows))
}

/// `_load_clingen()`: each symbol's ClinGen haploinsufficiency score (the first
/// record of a symbol wins), also under its resolved symbol.
pub fn load_clingen(path: &str, resolver: &HgncResolver) -> Res<OrderedMap<Option<i128>>> {
    let (header, rows) = read_text_table(path)?;
    let at = |name: &str| header.iter().position(|h| h == name);
    let (gene, score) = (at("#Gene Symbol"), at("Haploinsufficiency Score"));
    let cell = |row: &Vec<String>, i: Option<usize>| i.and_then(|i| row.get(i)).map_or(String::new(), |s| s.clone());
    let mut by_symbol = OrderedMap::default();
    for row in &rows {
        let symbol = clean_text(&cell(row, gene));
        if symbol.is_empty() {
            continue;
        }
        let value = safe_int(&cell(row, score));
        let resolved = resolver.resolve(&symbol, false);
        by_symbol.set_default(symbol, value);
        if !resolved.is_empty() {
            by_symbol.set_default(resolved, value);
        }
    }
    Ok(by_symbol)
}

/// `_load_loeuf()`: each gene's lowest LOEUF (`oe_lof_upper`) over its
/// canonical transcripts, else over all of them; genes in sorted order,
/// canonical ones first; then each value also under its resolved symbol.
pub fn load_loeuf(path: &str, resolver: &HgncResolver) -> Res<OrderedMap<f64>> {
    let (header, rows) = read_text_table(path)?;
    let at = |name: &str| header.iter().position(|h| h == name);
    let (g, c, v) = (at("#gene"), at("canonical"), at("oe_lof_upper"));
    let cell = |row: &Vec<String>, i: Option<usize>| i.and_then(|i| row.get(i)).map_or(String::new(), |s| s.clone());
    let mut all: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let mut canonical: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for row in &rows {
        let gene = cell(row, g);
        let value = safe_float(&cell(row, v));
        all.entry(gene.clone()).or_default().push(value);
        if cell(row, c).to_lowercase() == "true" {
            canonical.entry(gene).or_default().push(value);
        }
    }
    // `min(values)` keeps the first of equal values
    let lowest = |values: &[f64]| values.iter().copied().filter(|x| !x.is_nan())
        .fold(None, |best: Option<f64>, x| match best { Some(b) if b <= x => Some(b), _ => Some(x) });
    let mut out: OrderedMap<f64> = OrderedMap::default();
    for (gene, values) in &canonical {
        if let Some(x) = lowest(values) {
            out.set_default(gene.clone(), x);
        }
    }
    for (gene, values) in &all {
        if out.contains_key(gene) {
            continue;
        }
        if let Some(x) = lowest(values) {
            out.insert(gene.clone(), x);
        }
    }
    let mut resolved_out = out.clone();
    for (gene, value) in out.entries() {
        let resolved = resolver.resolve(gene, false);
        if !resolved.is_empty() {
            resolved_out.set_default(resolved, *value);
        }
    }
    Ok(resolved_out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolver_and_tables() {
        let hgnc = HgncResolver::parse("hgnc_id\tsymbol\tprev_symbol\talias_symbol\nHGNC:1\tAAA\tOLD1\tX1|Y1\n\
            HGNC:2\tBBB\t\tX1\n");
        assert_eq!(hgnc.resolve("aaa", false), "AAA");
        assert_eq!(hgnc.resolve("OLD1", false), "AAA");
        assert_eq!(hgnc.resolve("Y1", false), "AAA");
        // an alias two rows share is ambiguous: the query stays
        assert_eq!(hgnc.resolve("X1", false), "X1");
        assert_eq!(hgnc.resolve("ZZZ", false), "ZZZ");
        assert_eq!(hgnc.resolve(" nan ", false), "");
        let dir = std::env::temp_dir().join(format!("privasv_hub_resources_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = |n: &str| dir.join(n).to_str().unwrap().to_string();
        std::fs::write(p("clingen.tsv"), "#Gene Symbol\tHaploinsufficiency Score\nOLD1\t3\nOLD1\t1\nBBB\t30\n").unwrap();
        let clingen = load_clingen(&p("clingen.tsv"), &hgnc).unwrap();
        assert_eq!(clingen.get("OLD1"), Some(&Some(3)));
        assert_eq!(clingen.get("AAA"), Some(&Some(3)));
        assert_eq!(clingen.get("BBB"), Some(&Some(30)));
        std::fs::write(p("loeuf.tsv"), "#gene\tcanonical\toe_lof_upper\nAAA\tfalse\t0.1\nAAA\ttrue\t0.5\nBBB\tfalse\t0.9\n\
            BBB\tfalse\tNA\n").unwrap();
        let loeuf = load_loeuf(&p("loeuf.tsv"), &hgnc).unwrap();
        // the canonical transcript's value wins over a lower one of another transcript
        assert_eq!(loeuf.get("AAA"), Some(&0.5));
        assert_eq!(loeuf.get("BBB"), Some(&0.9));
        std::fs::write(p("cache.json"), r#"{"_meta": {"schema_version": "1.2"}, "genes": {"OLD1": {"conditions": {}},
            "AAA": {"conditions": {"c": {}}}}}"#).unwrap();
        let cache = ConditionCache::read(&p("cache.json"), &hgnc).unwrap();
        // the file's order: OLD1 comes first and takes AAA as its resolved symbol; AAA's own spelling overrides it
        assert!(cache.gene("OLD1").unwrap()["conditions"].as_object().unwrap().is_empty());
        assert!(!cache.gene("AAA").unwrap()["conditions"].as_object().unwrap().is_empty());
        std::fs::remove_dir_all(&dir).ok();
    }
}
