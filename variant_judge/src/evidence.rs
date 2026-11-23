//! The values Nirvana attaches to a record from its data sources, besides
//! the transcripts (user, 23 November 2026: "in the first NirVanna reader
//! step, you should read all usefull annotation values NirVanna provides").
//! The reader only reads and writes them: it applies no cutoff and judges no
//! match. Later steps decide what a value means for a record.
//!
//! Nirvana annotates a record by one of two routes:
//!
//!   small variant       alleles written out. Population blocks hold the
//!                       values of the record's own allele (gnomAD genomes
//!                       and exomes, TOPMed, 1000 Genomes); ClinVar entries
//!                       start at the record's position, and
//!                       isAlleleSpecific marks the ones with its allele.
//!   structural variant  symbolic alleles and breakends. Every source gives
//!                       a list of its entries that overlap the record (or
//!                       hold a breakend's position), with two overlap
//!                       shares for records that have a span.
//!
//! Three tables, with <stem> in front:
//!
//!   _Nirvana_Evidence.tsv.gz          one row per record
//!   _Nirvana_Evidence_Links.tsv.gz    one row per record and source entry
//!   _Nirvana_Evidence_Entries.tsv.gz  one row per distinct source entry
//!
//! An entry is written once, the first time a record lists it. When a
//! source lists the same identifier again with other values (ClinGen and
//! DECIPHER do), that version is written too, as identifier#2, #3 and so
//! on, and counted (evidence_same_id_other_values); the link names the
//! version the record was given.
//! mutual_overlap is Nirvana's reciprocalOverlap (the smaller of the two
//! covered shares), entry_share its annotationOverlap (the share of the
//! entry the record covers); both are absent for breakends.
//!
//! Population groups are packed as group=frequency/number/count/homozygotes
//! joined by ';', '.' for a value Nirvana does not give. frequency_unit says
//! what the frequency counts: alleles (gnomAD-SV, 1000 Genomes) or people
//! (gnomAD CNV site frequency, DECIPHER).
use crate::io::{put_str, Res};
use crate::nirvana::text;
use crate::text::{Tally, EMPTY};
use serde::de::{Deserialize, Deserializer, MapAccess, Visitor};
use serde_json::Value;
use std::borrow::Cow;
use std::collections::hash_map::DefaultHasher;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt;
use std::hash::{Hash, Hasher};
use std::io::Write;

static NULL: Value = Value::Null;

/// One JSON object as its keys and values, in file order.
#[derive(Default)]
pub struct Fields<'a>(pub Vec<(Cow<'a, str>, Value)>);

struct Key<'a>(Cow<'a, str>);

impl<'de: 'a, 'a> Deserialize<'de> for Key<'a> {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = Key<'de>;
            fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
                f.write_str("a key")
            }
            fn visit_borrowed_str<E>(self, s: &'de str) -> Result<Key<'de>, E> {
                Ok(Key(Cow::Borrowed(s)))
            }
            fn visit_str<E>(self, s: &str) -> Result<Key<'de>, E> {
                Ok(Key(Cow::Owned(s.to_string())))
            }
        }
        d.deserialize_str(V)
    }
}

impl<'de: 'a, 'a> Deserialize<'de> for Fields<'a> {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = Fields<'de>;
            fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
                f.write_str("an object")
            }
            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Fields<'de>, A::Error> {
                let mut all = Vec::with_capacity(map.size_hint().unwrap_or(16));
                while let Some(key) = map.next_key::<Key>()? {
                    all.push((key.0, map.next_value::<Value>()?));
                }
                Ok(Fields(all))
            }
        }
        d.deserialize_map(V)
    }
}

impl Fields<'_> {
    pub fn get(&self, key: &str) -> &Value {
        self.0.iter().find(|(k, _)| k == key).map_or(&NULL, |(_, v)| v)
    }
    fn word(&self, key: &str) -> String {
        text(self.get(key))
    }
    /// yes or no for a flag Nirvana writes only when it is true.
    fn flag(&self, key: &str) -> String {
        if self.get(key).as_bool().unwrap_or(false) { "yes" } else { "no" }.into()
    }
}

/// Review stars from ClinVar's review status, as history_matcher counts
/// them (history_matcher/src/clinvar.rs).
pub fn stars(review: &str) -> u8 {
    match review.replace('_', " ").to_lowercase().trim() {
        "practice guideline" => 4,
        "reviewed by expert panel" => 3,
        "criteria provided, multiple submitters, no conflicts" => 2,
        "criteria provided, single submitter" => 1,
        "criteria provided, conflicting classifications" => 1,
        _ => 0,
    }
}

/// A frequency key of a population block, as (group, slot): the slots are
/// frequency (Af, or Sf, a site frequency), number (An), count (Ac) and
/// homozygotes (Hc).
fn population_key(key: &str) -> Option<(&str, usize)> {
    if key.len() < 3 || !key.is_char_boundary(key.len() - 2) {
        return None;
    }
    let (group, end) = key.split_at(key.len() - 2);
    let slot = match end {
        "Af" | "Sf" => 0,
        "An" => 1,
        "Ac" => 2,
        "Hc" => 3,
        _ => return None,
    };
    group.bytes().all(|b| b.is_ascii_lowercase()).then_some((group, slot))
}

/// The values of a population block: those of all people, then the
/// ancestry groups and the two sexes, packed.
pub struct Population {
    pub all: [String; 4],
    pub groups: String,
    pub sexes: String,
}

fn none4() -> [String; 4] {
    std::array::from_fn(|_| EMPTY.to_string())
}

pub fn population(f: &Fields) -> Population {
    let mut by: BTreeMap<&str, [String; 4]> = BTreeMap::new();
    for (k, v) in &f.0 {
        if let Some((group, slot)) = population_key(k) {
            by.entry(group).or_insert_with(none4)[slot] = text(v);
        }
    }
    let all = by.remove("all").unwrap_or_else(none4);
    let pack = |items: Vec<(&str, [String; 4])>| {
        let s = items.iter().map(|(g, v)| format!("{}={}", g, v.join("/"))).collect::<Vec<_>>().join(";");
        if s.is_empty() { EMPTY.to_string() } else { s }
    };
    let sexes: Vec<_> = ["female", "male"].iter().filter_map(|s| by.remove(s).map(|v| (*s, v))).collect();
    Population { all, groups: pack(by.into_iter().collect()), sexes: pack(sexes) }
}

/// The columns of one small-variant population block; `columns` picks from
/// af, an, ac, hom, failed_filter, coverage, groups, sexes.
pub fn small_block(f: Option<&Fields>, columns: &[&str]) -> Vec<String> {
    let Some(f) = f else { return vec![EMPTY.to_string(); columns.len()] };
    let p = population(f);
    columns
        .iter()
        .map(|c| match *c {
            "af" => p.all[0].clone(),
            "an" => p.all[1].clone(),
            "ac" => p.all[2].clone(),
            "hom" => p.all[3].clone(),
            "failed_filter" => f.flag("failedFilter"),
            "coverage" => f.word("coverage"),
            "groups" => p.groups.clone(),
            _ => p.sexes.clone(),
        })
        .collect()
}

/// The keys of a small-variant population block that no column holds.
pub fn small_left_out<'f>(f: &'f Fields) -> impl Iterator<Item = &'f str> {
    f.0.iter().map(|(k, _)| k.as_ref()).filter(|k| population_key(k).is_none() && !matches!(*k, "failedFilter" | "coverage"))
}

fn clean(s: &str) -> String {
    s.replace(['\t', '\n', '\r'], " ").replace('|', "/")
}

fn joined(items: Vec<String>, by: &str) -> String {
    if items.is_empty() { EMPTY.into() } else { items.join(by) }
}

/// SpliceAI of a record: genes with a value, the largest score, and every
/// value as gene|effect=score@distance, the genes joined by ';'.
pub fn spliceai(list: &[Fields]) -> Vec<String> {
    let mut best: Option<f64> = None;
    let mut genes = Vec::new();
    for f in list {
        let mut effects: BTreeMap<String, [String; 2]> = BTreeMap::new();
        for (k, v) in &f.0 {
            let stem = k.trim_end_matches(|c: char| c.is_ascii_digit());
            let number = &k[stem.len()..];
            let (kind, slot) = match (stem.strip_suffix("Score"), stem.strip_suffix("Distance")) {
                (Some(kind), _) => (kind, 0),
                (_, Some(kind)) => (kind, 1),
                _ => continue,
            };
            let mut name = String::new();
            for c in kind.chars() {
                if c.is_ascii_uppercase() {
                    name.push('_');
                }
                name.push(c.to_ascii_lowercase());
            }
            if !matches!(number, "" | "0") {
                name.push_str(number);
            }
            effects.entry(name).or_insert_with(|| [EMPTY.to_string(), EMPTY.to_string()])[slot] = text(v);
            if slot == 0 {
                if let Some(x) = v.as_f64() {
                    best = Some(best.map_or(x, |b: f64| b.max(x)));
                }
            }
        }
        let mut item = vec![clean(&f.word("geneId"))];
        item.extend(effects.iter().map(|(name, v)| format!("{}={}@{}", name, v[0], v[1])));
        genes.push(item.join("|"));
    }
    let top = best.map_or(EMPTY.to_string(), |x| text(&serde_json::json!(x)));
    vec![list.len().to_string(), top, joined(genes, ";")]
}

/// Known fusion gene pairs of a record (FusionCatcher): their number, and
/// each as first>second with its sources and flags.
pub fn known_fusions(list: &[Value]) -> Vec<String> {
    let names = |v: &Value| -> String {
        v.as_array().map(|a| a.iter().filter_map(Value::as_str).map(clean).collect::<Vec<_>>().join(",")).unwrap_or_default()
    };
    let items: Vec<String> = list
        .iter()
        .map(|e| {
            let g = &e["genes"];
            let mut item = vec![format!("{}>{}", clean(&text(&g["first"]["hgnc"])), clean(&text(&g["second"]["hgnc"])))];
            for (key, label) in [("germlineSources", "germline"), ("somaticSources", "somatic")] {
                let s = names(&e[key]);
                if !s.is_empty() {
                    item.push(format!("{}={}", label, s));
                }
            }
            let on = |v: &Value| v.as_bool().unwrap_or(false);
            for (set, label) in [(on(&g["isParalogPair"]), "paralog_pair"), (on(&g["isPseudogenePair"]), "pseudogene_pair"),
                (on(&g["isReadthrough"]), "readthrough"), (on(&g["first"]["isOncogene"]), "first_is_oncogene"),
                (on(&g["second"]["isOncogene"]), "second_is_oncogene")]
            {
                if set {
                    item.push(label.into());
                }
            }
            item.join("|")
        })
        .collect();
    vec![list.len().to_string(), joined(items, ";")]
}

/// Counts as name:count in name order, joined by ','.
pub fn tallied<'x>(names: impl Iterator<Item = &'x str>) -> String {
    let mut by: BTreeMap<&str, u64> = BTreeMap::new();
    for n in names {
        *by.entry(n).or_default() += 1;
    }
    joined(by.iter().map(|(k, n)| format!("{}:{}", k, n)).collect(), ",")
}

/// The sources that list entries: Nirvana's key, then the name written.
pub const SOURCES: [(&str, &str); 8] = [("clinvar", "clinvar"), ("clingen", "clingen"),
    ("clingenDosageSensitivityMap", "clingen_dosage"), ("decipher", "decipher"), ("gnomad", "gnomad_sv"),
    ("gnomad-cnv", "gnomad_cnv"), ("oneKg", "onekg_sv"), ("mitomap", "mitomap")];

pub const LINK_COLUMNS: [&str; 10] = ["variant_id", "chrom", "pos", "end", "variant_type", "source", "entry_id",
    "mutual_overlap", "entry_share", "allele_specific"];

pub const ENTRY_COLUMNS: [&str; 29] = ["source", "entry_id", "entry_type", "chrom", "begin", "end", "classification",
    "review_status", "stars", "date_last_evaluated", "last_updated", "conditions", "frequency_unit", "frequency",
    "number", "count", "homozygotes", "failed_filter", "groups", "sexes", "observed_gains", "observed_losses",
    "validated", "haploinsufficiency", "triplosensitivity", "deletion_frequency", "deletions",
    "duplication_frequency", "duplications"];

const SPAN: [&str; 5] = ["chromosome", "begin", "end", "reciprocalOverlap", "annotationOverlap"];

/// The keys of an entry that a column holds, besides SPAN.
fn read_keys(source: &str) -> &'static [&'static str] {
    match source {
        "clinvar" => &["accession", "version", "variantType", "isAlleleSpecific", "classifications", "dateLastUpdated"],
        "clingen" => &["id", "variantType", "clinicalInterpretation", "phenotypes", "observedGains", "observedLosses",
            "validated"],
        "clingen_dosage" => &["haploinsufficiency", "triplosensitivity"],
        "decipher" => &["sampleSize", "deletionFrequency", "numDeletions", "duplicationFrequency", "numDuplications"],
        "gnomad_sv" | "gnomad_cnv" => &["variantId", "variantType", "failedFilter"],
        "onekg_sv" => &["id", "variantType"],
        _ => &["variantType"],
    }
}

fn has_population(source: &str) -> bool {
    matches!(source, "gnomad_sv" | "gnomad_cnv" | "onekg_sv")
}

/// The name that tells one entry of a source from another: the source's
/// own identifier, else the entry's place.
pub fn entry_id(source: &str, f: &Fields) -> String {
    let own = match source {
        "clinvar" => match (f.word("accession"), f.word("version")) {
            (a, _) if a == EMPTY => a,
            (a, v) if v == EMPTY => a,
            (a, v) => format!("{}.{}", a, v),
        },
        "clingen" | "onekg_sv" => f.word("id"),
        "gnomad_sv" | "gnomad_cnv" => f.word("variantId"),
        _ => EMPTY.to_string(),
    };
    if own != EMPTY {
        return clean(&own);
    }
    let place = format!("{}:{}-{}", f.word("chromosome"), f.word("begin"), f.word("end"));
    match f.word("variantType") {
        t if t == EMPTY => place,
        t => format!("{}:{}", place, t),
    }
}

/// One entry as the columns of ENTRY_COLUMNS.
pub fn entry_row(source: &str, id: &str, f: &Fields) -> Vec<String> {
    let mut row = vec![EMPTY.to_string(); ENTRY_COLUMNS.len()];
    let mut set = |name: &str, value: String| {
        if let Some(i) = ENTRY_COLUMNS.iter().position(|c| *c == name) {
            row[i] = value;
        }
    };
    set("source", source.into());
    set("entry_id", id.into());
    set("entry_type", f.word("variantType"));
    set("chrom", f.word("chromosome"));
    set("begin", f.word("begin"));
    set("end", f.word("end"));
    match source {
        "clinvar" => {
            let germline = &f.get("classifications")["germlineClassification"];
            let review = text(&germline["reviewStatus"]);
            set("classification", text(&germline["classification"]));
            set("stars", if review == EMPTY { EMPTY.into() } else { stars(&review).to_string() });
            set("review_status", review);
            set("date_last_evaluated", text(&germline["dateLastEvaluated"]));
            set("last_updated", f.word("dateLastUpdated"));
            let mut names: Vec<String> = Vec::new();
            for condition in germline["conditions"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
                for t in condition["traits"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
                    if let Some(name) = t["name"]["value"].as_str().map(clean) {
                        if !name.is_empty() && !names.contains(&name) {
                            names.push(name);
                        }
                    }
                }
            }
            set("conditions", joined(names, "|"));
        }
        "clingen" => {
            set("classification", f.word("clinicalInterpretation"));
            let names: Vec<String> = f.get("phenotypes").as_array().map(Vec::as_slice).unwrap_or(&[]).iter()
                .filter_map(Value::as_str).map(clean).collect();
            set("conditions", joined(names, "|"));
            set("observed_gains", f.word("observedGains"));
            set("observed_losses", f.word("observedLosses"));
            set("validated", f.flag("validated"));
        }
        "clingen_dosage" => {
            set("haploinsufficiency", f.word("haploinsufficiency"));
            set("triplosensitivity", f.word("triplosensitivity"));
        }
        "decipher" => {
            set("frequency_unit", "people".into());
            set("number", f.word("sampleSize"));
            set("deletion_frequency", f.word("deletionFrequency"));
            set("deletions", f.word("numDeletions"));
            set("duplication_frequency", f.word("duplicationFrequency"));
            set("duplications", f.word("numDuplications"));
        }
        s if has_population(s) => {
            let p = population(f);
            set("frequency_unit", if s == "gnomad_cnv" { "people" } else { "alleles" }.into());
            for (name, value) in ["frequency", "number", "count", "homozygotes"].iter().zip(p.all) {
                set(name, value);
            }
            set("groups", p.groups);
            set("sexes", p.sexes);
            if s != "onekg_sv" {
                set("failed_filter", f.flag("failedFilter"));
            }
        }
        _ => {}
    }
    row
}

/// The keys of an entry that no column holds.
pub fn entry_left_out<'f>(source: &str, f: &'f Fields) -> Vec<&'f str> {
    let read = read_keys(source);
    f.0.iter()
        .map(|(k, _)| k.as_ref())
        .filter(|k| !SPAN.contains(k) && !read.contains(k) && !(has_population(source) && population_key(k).is_some()))
        .collect()
}

/// Writes the links and the distinct entries.
pub struct Entries<W: Write> {
    pub links: W,
    pub entries: W,
    // per source and identifier: a mark of each version written
    seen: HashMap<(usize, String), Vec<u64>>,
    pub counts: Tally,
}

impl<W: Write> Entries<W> {
    pub fn new(mut links: W, mut entries: W) -> Res<Self> {
        put_str(&mut links, &LINK_COLUMNS)?;
        put_str(&mut entries, &ENTRY_COLUMNS)?;
        Ok(Entries { links, entries, seen: HashMap::new(), counts: Tally::default() })
    }

    /// One source's entries of one record; `key` is the record's five key
    /// columns. Returns the entries and, for the small-variant route
    /// (`allele_route`), how many carry the record's own allele.
    pub fn add(&mut self, key: &str, source: usize, list: &[Fields], allele_route: bool) -> Res<(usize, usize)> {
        let (json_key, name) = SOURCES[source];
        let mut own = 0;
        for f in list {
            let mut id = entry_id(name, f);
            let mut row = entry_row(name, &id, f);
            let mut h = DefaultHasher::new();
            row[2..].hash(&mut h);
            let mark = h.finish();
            let versions = self.seen.entry((source, id.clone())).or_default();
            let version = versions.iter().position(|m| *m == mark).unwrap_or(versions.len());
            if version > 0 {
                id = format!("{}#{}", id, version + 1);
                row[1] = id.clone();
            }
            if version == versions.len() {
                versions.push(mark);
                put_str(&mut self.entries, &row.iter().map(String::as_str).collect::<Vec<_>>())?;
                self.counts.add(format!("evidence_entries:{}", name), 1);
                if version > 0 {
                    self.counts.add(format!("evidence_same_id_other_values:{}", name), 1);
                }
                for k in entry_left_out(name, f) {
                    self.counts.add(format!("left_out_of_entries:{}.{}", json_key, k), 1);
                }
            }
            let specific = if allele_route { f.flag("isAlleleSpecific") } else { EMPTY.to_string() };
            own += (specific == "yes") as usize;
            put_str(&mut self.links, &[key, name, &id, &f.word("reciprocalOverlap"), &f.word("annotationOverlap"), &specific])?;
        }
        self.counts.add(format!("evidence_links:{}", name), list.len() as u64);
        self.counts.add(format!("evidence_records:{}", name), !list.is_empty() as u64);
        Ok((list.len(), own))
    }
}

/// Distinct text values in name order, joined by ','.
pub fn distinct(values: impl Iterator<Item = String>) -> String {
    let set: BTreeSet<String> = values.filter(|v| !v.is_empty() && v != EMPTY).collect();
    joined(set.into_iter().collect(), ",")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fields(json: &str) -> Fields<'_> {
        serde_json::from_str(json).unwrap()
    }

    #[test]
    fn population_values_by_group() {
        let f = fields(r#"{"allAf":0.01,"allAn":2000,"allAc":20,"allHc":1,"afrAf":0.5,"afrAn":4,"femaleAc":7,
            "failedFilter":true,"coverage":30,"variantId":"X"}"#);
        let p = population(&f);
        assert_eq!(p.all, ["0.01", "2000", "20", "1"]);
        assert_eq!(p.groups, "afr=0.5/4/./.");
        assert_eq!(p.sexes, "female=././7/.");
        assert_eq!(small_block(Some(&f), &["af", "hom", "failed_filter", "coverage"]), ["0.01", "1", "yes", "30"]);
        assert_eq!(small_block(None, &["af", "an"]), [".", "."]);
        assert_eq!(small_left_out(&f).collect::<Vec<_>>(), ["variantId"]);
        assert_eq!(population_key("afrSf"), Some(("afr", 0)));
        assert_eq!(population_key("variantId"), None);
        assert_eq!(population_key("An"), None);
    }

    #[test]
    fn entries_of_each_source() {
        let c = fields(r#"{"accession":"VCV000000001","version":"3","variantType":"copy_number_gain","chromosome":"7",
            "begin":10,"end":90,"reciprocalOverlap":0.5,"classifications":{"germlineClassification":{
            "classification":"Pathogenic","reviewStatus":"criteria provided, single submitter",
            "conditions":[{"traits":[{"name":{"value":"A|B"}},{"name":{"value":"A|B"}}]}]}},"rcvs":[]}"#);
        assert_eq!(entry_id("clinvar", &c), "VCV000000001.3");
        let row = entry_row("clinvar", "VCV000000001.3", &c);
        assert_eq!(&row[..12], ["clinvar", "VCV000000001.3", "copy_number_gain", "7", "10", "90", "Pathogenic",
            "criteria provided, single submitter", "1", ".", ".", "A/B"]);
        assert_eq!(entry_left_out("clinvar", &c), ["rcvs"]);
        let d = fields(r#"{"chromosome":"7","begin":1,"end":9,"sampleSize":40,"numDeletions":2,"deletionFrequency":0.05,
            "numDuplications":0,"duplicationFrequency":0}"#);
        assert_eq!(entry_id("decipher", &d), "7:1-9");
        let row = entry_row("decipher", "7:1-9", &d);
        assert_eq!(&row[12..], ["people", ".", "40", ".", ".", ".", ".", ".", ".", ".", ".", ".", ".", "0.05", "2", "0",
            "0"]);
        let g = fields(r#"{"variantId":"S1","variantType":"deletion","chromosome":"7","begin":1,"end":9,"allAf":0.2,
            "allAn":10,"allAc":2,"allHc":0,"othAf":1,"othAn":2,"maleAf":0.1}"#);
        let row = entry_row("gnomad_sv", "S1", &g);
        assert_eq!(&row[12..20], ["alleles", "0.2", "10", "2", "0", "no", "oth=1/2/./.", "male=0.1/././."]);
        assert!(entry_left_out("gnomad_sv", &g).is_empty());
        assert_eq!(stars("reviewed by expert panel"), 3);
        assert_eq!(stars("no assertion criteria provided"), 0);
    }

    #[test]
    fn an_entry_is_written_once() {
        let a = fields(r#"{"variantId":"S1","variantType":"deletion","begin":1,"end":9,"allAf":0.2}"#);
        let b = fields(r#"{"variantId":"S1","variantType":"deletion","begin":1,"end":9,"allAf":0.3,"isAlleleSpecific":true}"#);
        let mut e = Entries::new(Vec::new(), Vec::new()).unwrap();
        assert_eq!(e.add("R1\tchr7\t1\t9\tdeletion", 4, &[a], false).unwrap(), (1, 0));
        assert_eq!(e.add("R2\tchr7\t1\t9\tdeletion", 4, &[b], true).unwrap(), (1, 1));
        let again = fields(r#"{"variantId":"S1","variantType":"deletion","begin":1,"end":9,"allAf":0.2}"#);
        let other = fields(r#"{"variantId":"S1","variantType":"deletion","begin":1,"end":9,"allAf":0.3}"#);
        e.add("R3\tchr7\t1\t9\tdeletion", 4, &[again, other], false).unwrap();
        // the header, S1 and its second version S1#2
        let entries = String::from_utf8(e.entries).unwrap();
        assert_eq!(entries.lines().count(), 3);
        assert!(entries.lines().last().unwrap().starts_with("gnomad_sv\tS1#2\tdeletion\t"));
        let links = String::from_utf8(e.links).unwrap();
        let named: Vec<&str> = links.lines().skip(1).map(|l| l.split('\t').nth(6).unwrap()).collect();
        assert_eq!(named, ["S1", "S1#2", "S1", "S1#2"]);
        assert!(links.lines().nth(2).unwrap().ends_with("\tyes"));
        assert_eq!(e.counts.0["evidence_same_id_other_values:gnomad_sv"], 1);
        assert_eq!(e.counts.0["evidence_entries:gnomad_sv"], 2);
        assert_eq!(e.counts.0["evidence_links:gnomad_sv"], 4);
    }

    #[test]
    fn spliceai_and_known_fusions() {
        let s = fields(r#"{"geneId":"ENSG1","donorLossScore0":0.9,"donorLossDistance0":-3,"acceptorGainScore0":0.05}"#);
        assert_eq!(spliceai(&[s]), ["1", "0.9", "ENSG1|acceptor_gain=0.05@.|donor_loss=0.9@-3"]);
        assert_eq!(spliceai(&[]), ["0", ".", "."]);
        let f: Value = serde_json::from_str(r#"{"genes":{"first":{"hgnc":"A","isOncogene":true},"second":{"hgnc":"B"},
            "isReadthrough":true},"germlineSources":["Healthy","Illumina Body Map 2.0"]}"#).unwrap();
        assert_eq!(known_fusions(&[f]), ["1", "A>B|germline=Healthy,Illumina Body Map 2.0|readthrough|first_is_oncogene"]);
        assert_eq!(tallied(["b", "a", "b"].into_iter()), "a:1,b:2");
    }
}
