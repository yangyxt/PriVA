//! PriVA's own caches, read as the tagged lines that PriVA's program writes:
//!   priva cache-export CACHE --input CACHE.rkyv --output -
//! (PriVA rust/src/cache_convert/common.rs, branch
//! feature/nextflow-rust-migration at dd377a6f). Each line is [key, value];
//! every value is tagged with its Python type, floats as their bits. A cache
//! that still is a Python pickle is converted first by
//! "priva cache-convert CACHE --pickle PICKLE --output CACHE.rkyv".
//!
//! Three tables are made from these lines:
//!   priva-intolerant-list       all_intolerant_domains as plain text, one
//!                               'gene ID:source:domain ID' per line, sorted
//!   priva-clinvar-exons         transcript, exon key, then the median and
//!                               the largest population allele frequency of
//!                               the pathogenic ClinVar variants in that
//!                               exon, and their number (PVS1 reads the
//!                               median)
//!   priva-clinvar-transcripts   the transcripts with a pathogenic or likely
//!                               pathogenic record at two stars or better
//!                               (PriVA's gene_level_pathogenic), with the
//!                               cache they came from ('aa' or 'splice')
use crate::io::{create, create_gz, finish_gz, open, put, Res};
use crate::text::repr;
use clap::Args as ClapArgs;
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, Write};

/// A Python value of a cache.
#[derive(Debug, PartialEq)]
pub enum Py {
    None,
    Bool(bool),
    Int(i64),
    Float(f64),
    Text(String),
    List(Vec<Py>),
    Tuple(Vec<Py>),
    Set(Vec<Py>),
    Dict(Vec<(Py, Py)>),
}

impl Py {
    pub fn text(&self) -> Option<&str> {
        match self { Py::Text(s) => Some(s), _ => None }
    }
    /// Python's float(value) of a number.
    fn float(&self) -> Option<f64> {
        match self {
            Py::Float(x) => Some(*x),
            Py::Int(n) => Some(*n as f64),
            Py::Bool(b) => Some(*b as u8 as f64),
            _ => None,
        }
    }
    fn items(&self) -> Option<&[Py]> {
        match self { Py::List(v) | Py::Tuple(v) | Py::Set(v) => Some(v), _ => None }
    }
    fn get(&self, key: &str) -> Option<&Py> {
        match self { Py::Dict(d) => d.iter().find(|(k, _)| k.text() == Some(key)).map(|(_, v)| v), _ => None }
    }
    fn pairs(&self) -> Option<&[(Py, Py)]> {
        match self { Py::Dict(d) => Some(d), _ => None }
    }
}

fn decode(v: Value) -> Res<Py> {
    let odd = |what: &str| format!("not a line of priva cache-export: {}", what);
    let Value::Array(a) = v else { return Err(odd("a value without a tag")) };
    let mut a = a.into_iter();
    let tag = a.next().and_then(|t| t.as_str().map(String::from)).ok_or_else(|| odd("a value without a tag"))?;
    let content = a.next();
    let list = |c: Option<Value>| -> Res<Vec<Py>> {
        match c {
            Some(Value::Array(v)) => v.into_iter().map(decode).collect(),
            _ => Err(odd("a container without its items")),
        }
    };
    let word = |c: &Option<Value>| c.as_ref().and_then(Value::as_str).map(String::from).ok_or_else(|| odd(&tag));
    Ok(match tag.as_str() {
        "none" | "pandas.NA" => Py::None,
        "bool" => Py::Bool(content.as_ref().and_then(Value::as_bool).ok_or_else(|| odd("bool"))?),
        "int" | "numpy.int32" => Py::Int(word(&content)?.parse().map_err(|_| odd("int"))?),
        "float" => Py::Float(f64::from_bits(u64::from_str_radix(&word(&content)?, 16).map_err(|_| odd("float"))?)),
        "numpy.float32" =>
            Py::Float(f32::from_bits(u32::from_str_radix(&word(&content)?, 16).map_err(|_| odd("float"))?) as f64),
        "str" => match content { Some(Value::String(s)) => Py::Text(s), _ => return Err(odd("str")) },
        "list" => Py::List(list(content)?),
        "tuple" => Py::Tuple(list(content)?),
        "set" | "frozenset" => Py::Set(list(content)?),
        "dict" => {
            let Some(Value::Array(pairs)) = content else { return Err(odd("dict")) };
            let mut d = Vec::with_capacity(pairs.len());
            for p in pairs {
                let Value::Array(mut kv) = p else { return Err(odd("dict")) };
                let (Some(value), Some(key)) = (kv.pop(), kv.pop()) else { return Err(odd("dict")) };
                d.push((decode(key)?, decode(value)?));
            }
            Py::Dict(d)
        }
        other => return Err(odd(other)),
    })
}

/// Calls `each` on every key and value of an export ('-': standard input);
/// returns the number of entries.
pub fn read(path: &str, mut each: impl FnMut(Py, Py) -> Res<()>) -> Res<usize> {
    let reader: Box<dyn BufRead> = if path == "-" { Box::new(std::io::BufReader::new(std::io::stdin())) } else { open(path)? };
    let mut n = 0;
    for line in reader.lines() {
        let line = line.map_err(|e| format!("{}: {}", path, e))?;
        if line.is_empty() {
            continue;
        }
        let v: Value = serde_json::from_str(&line).map_err(|e| format!("{}: {}", path, e))?;
        let Value::Array(mut kv) = v else { return Err(format!("{}: a line is not [key, value]", path)) };
        let (Some(value), Some(key)) = (kv.pop(), kv.pop()) else {
            return Err(format!("{}: a line is not [key, value]", path));
        };
        each(decode(key)?, decode(value)?)?;
        n += 1;
    }
    Ok(n)
}

#[derive(ClapArgs)]
pub struct ListArgs {
    /// Lines of "priva cache-export all_intolerant_domains" ('-': standard input)
    #[arg(long)]
    pub lines: String,
    /// List to write (.txt.gz)
    #[arg(long)]
    pub out: String,
}

pub fn intolerant_list(a: ListArgs) -> Res<()> {
    let mut domains: BTreeSet<String> = BTreeSet::new();
    read(&a.lines, |_, value| {
        for d in value.items().ok_or("expected a set of texts")? {
            let d = d.text().filter(|d| d.matches(':').count() >= 2).ok_or(format!("unexpected entry: {:?}", d))?;
            domains.insert(d.to_string());
        }
        Ok(())
    })?;
    let mut w = create_gz(&a.out)?;
    for d in &domains {
        writeln!(w, "{}", d).map_err(|e| e.to_string())?;
    }
    finish_gz(w)?;
    eprintln!("intolerant domains written: {}", domains.len());
    Ok(())
}

#[derive(ClapArgs)]
pub struct ExonArgs {
    /// Lines of "priva cache-export clinvar_patho_exon_af_stat" ('-': standard input)
    #[arg(long)]
    pub lines: String,
    /// Exon table to write (.tsv.gz)
    #[arg(long)]
    pub out: String,
}

#[derive(ClapArgs)]
pub struct TranscriptArgs {
    /// Lines of "priva cache-export clinvar_aa_stat" or
    /// "clinvar_splice_stat" ('-': standard input)
    #[arg(long)]
    pub lines: String,
    /// Which of the two caches
    #[arg(long, value_parser = ["aa", "splice"])]
    pub source: String,
    #[arg(long)]
    pub out: String,
}

/// PriVA's review_stars (rust/src/acmg_step/acmg_ps1_pm5_known_variant.rs:38).
fn review_stars(status: &str) -> i64 {
    match status {
        "practice_guideline" => 4,
        "reviewed_by_expert_panel" => 3,
        "criteria_provided,_multiple_submitters,_no_conflicts" => 2,
        _ => 0,
    }
}

/// PriVA's gene_level_pathogenic (the same file, line 50): CLNSIG split on
/// , / | ; holds pathogenic or likely_pathogenic, at two stars or more.
fn gene_level_pathogenic(clnsig: &str, revstat: &str) -> bool {
    clnsig.split([',', '/', '|', ';']).map(str::trim)
        .any(|t| t.eq_ignore_ascii_case("pathogenic") || t.eq_ignore_ascii_case("likely_pathogenic"))
        && review_stars(revstat) >= 2
}

fn texts<'a>(v: Option<&'a Py>) -> Vec<&'a str> {
    v.and_then(Py::items).unwrap_or(&[]).iter().filter_map(Py::text).collect()
}

/// {protein position: {HGVSp: {"CLNSIG": [..], "CLNREVSTAT": [..]}}}
fn aa_qualifies(positions: &Py) -> bool {
    positions.pairs().unwrap_or(&[]).iter().flat_map(|(_, changes)| changes.pairs().unwrap_or(&[])).any(|(_, info)| {
        texts(info.get("CLNSIG")).into_iter().zip(texts(info.get("CLNREVSTAT")))
            .any(|(sig, status)| gene_level_pathogenic(sig, status))
    })
}

/// [{"clinvar_sig": .., "clinvar_review": .., ...}, ...]
fn splice_qualifies(records: &Py) -> bool {
    let text = |r: &Py, key: &str| r.get(key).and_then(|v| v.text().map(String::from)).unwrap_or_default();
    records.items().unwrap_or(&[]).iter()
        .any(|r| gene_level_pathogenic(&text(r, "clinvar_sig"), &text(r, "clinvar_review")))
}

pub fn clinvar_exons(a: ExonArgs) -> Res<()> {
    let mut exons: BTreeMap<String, BTreeMap<String, (f64, f64, usize)>> = BTreeMap::new();
    read(&a.lines, |tx, value| {
        let tx = tx.text().ok_or("a transcript key is not text")?.to_string();
        let by_exon = exons.entry(tx).or_default();
        for (key, v) in value.pairs().ok_or("a transcript's exons are not a dict")? {
            let v = v.items().filter(|v| v.len() > 4).ok_or("an exon entry is not a tuple of five or more")?;
            let number = |p: &Py| p.float().ok_or("an exon's allele frequency is not a number");
            by_exon.insert(key.text().ok_or("an exon key is not text")?.to_string(),
                (number(&v[0])?, number(&v[2])?, v[4].items().ok_or("an exon's values are not a list")?.len()));
        }
        Ok(())
    })?;
    let mut w = create_gz(&a.out)?;
    let mut n = 0;
    for (tx, by_exon) in &exons {
        for (key, (median, largest, count)) in by_exon {
            put(&mut w, &[tx.clone(), key.clone(), repr(*median), repr(*largest), count.to_string()])?;
            n += 1;
        }
    }
    finish_gz(w)?;
    eprintln!("exon entries {}", n);
    Ok(())
}

pub fn clinvar_transcripts(a: TranscriptArgs) -> Res<()> {
    let qualifies = if a.source == "aa" { aa_qualifies } else { splice_qualifies };
    let mut found: BTreeSet<String> = BTreeSet::new();
    read(&a.lines, |tx, value| {
        if qualifies(&value) {
            found.insert(tx.text().ok_or("a transcript key is not text")?.to_string());
        }
        Ok(())
    })?;
    let mut w = create(&a.out)?;
    for tx in &found {
        writeln!(w, "{}\t{}", tx, a.source).map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())?;
    eprintln!("{} transcripts with a qualifying record: {}", a.source, found.len());
    Ok(())
}

#[derive(ClapArgs)]
pub struct Pm1Args {
    /// Lines of "priva cache-export pm1_regions_pkl" ('-': standard input)
    #[arg(long)]
    pub lines: String,
    /// Region table to write (.tsv.gz)
    #[arg(long)]
    pub out: String,
}

/// PriVA's PM1 regions as a table: transcript_id (without version), source
/// (hcseeker: a mutational hotspot of HCSeeker; rmc: a missense-constrained
/// region of gnomAD, as PriVA's builder kept it), aa_start, aa_end. The
/// cache lists single residues; neighbouring residues are joined into runs.
/// The intolerant domains of the same cache are not written: the domain
/// lookup has them from all_intolerant_domains.
pub fn pm1_regions(a: Pm1Args) -> Res<()> {
    let mut runs: BTreeSet<(String, &'static str, i64, i64)> = BTreeSet::new();
    read(&a.lines, |key, value| {
        let source = match key.text() {
            Some("hcseeker_hotspots") => "hcseeker",
            Some("rmc_constrained") => "rmc",
            _ => return Ok(()),
        };
        for (transcript, residues) in value.pairs().ok_or("expected a dict of transcripts")? {
            let transcript = transcript.text().ok_or("a transcript that is not text")?;
            let transcript = transcript.split('.').next().unwrap_or(transcript);
            let mut all: Vec<i64> = residues.items().ok_or("expected a set of residues")?.iter()
                .map(|r| match r { Py::Int(n) => Ok(*n), other => Err(format!("unexpected residue: {:?}", other)) })
                .collect::<Res<Vec<_>>>()?;
            all.sort_unstable();
            all.dedup();
            let mut start = None;
            let mut last = 0;
            for r in all {
                match start {
                    Some(_) if r == last + 1 => {}
                    Some(s) => {
                        runs.insert((transcript.to_string(), source, s, last));
                        start = Some(r);
                    }
                    None => start = Some(r),
                }
                last = r;
            }
            if let Some(s) = start {
                runs.insert((transcript.to_string(), source, s, last));
            }
        }
        Ok(())
    })?;
    let mut w = create_gz(&a.out)?;
    writeln!(w, "transcript_id\tsource\taa_start\taa_end").map_err(|e| e.to_string())?;
    for (t, s, a, b) in &runs {
        writeln!(w, "{}\t{}\t{}\t{}", t, s, a, b).map_err(|e| e.to_string())?;
    }
    finish_gz(w)?;
    eprintln!("PM1 regions written: {}", runs.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pm1_regions_as_runs() {
        let dir = std::env::temp_dir().join(format!("privasv_pm1_regions_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_string_lossy().into_owned();
        let set = |v: &[i64]| format!("[\"set\",[{}]]", v.iter().map(|n| format!("[\"int\",\"{}\"]", n)).collect::<Vec<_>>().join(","));
        std::fs::write(f("lines"), format!(
            "[[\"str\",\"das_intolerant_domains\"],[\"set\",[[\"str\",\"G:Pfam:PF1\"]]]]\n\
             [[\"str\",\"hcseeker_hotspots\"],[\"dict\",[[[\"str\",\"ENST1.3\"],{}]]]]\n\
             [[\"str\",\"rmc_constrained\"],[\"dict\",[[[\"str\",\"ENST2\"],{}]]]]\n", set(&[12, 10, 11, 20]), set(&[5]))).unwrap();
        pm1_regions(Pm1Args { lines: f("lines"), out: f("out.tsv.gz") }).unwrap();
        let rows = crate::io::read_lines(&f("out.tsv.gz")).unwrap();
        assert_eq!(rows, ["transcript_id\tsource\taa_start\taa_end", "ENST1\thcseeker\t10\t12", "ENST1\thcseeker\t20\t20",
            "ENST2\trmc\t5\t5"]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn tagged_values() {
        let d = |s: &str| decode(serde_json::from_str(s).unwrap()).unwrap();
        assert_eq!(d(r#"["float","3f847ae147ae147b"]"#), Py::Float(0.01));
        assert_eq!(d(r#"["tuple",[["int","3"],["none"],["bool",true]]]"#),
            Py::Tuple(vec![Py::Int(3), Py::None, Py::Bool(true)]));
        let v = d(r#"["dict",[[["str","a"],["list",[["str","x"]]]]]]"#);
        assert_eq!(v.get("a").unwrap().items().unwrap()[0].text(), Some("x"));
        assert!(decode(serde_json::json!(["strange", 1])).is_err());
    }

    #[test]
    fn priva_gene_level_test() {
        let two = "criteria_provided,_multiple_submitters,_no_conflicts";
        assert!(gene_level_pathogenic("Pathogenic/Likely_pathogenic", two));
        assert!(gene_level_pathogenic("Benign| likely_pathogenic", "reviewed_by_expert_panel"));
        assert!(!gene_level_pathogenic("Pathogenic", "criteria_provided,_single_submitter"));
        assert!(!gene_level_pathogenic("Conflicting_classifications_of_pathogenicity", two));
    }
}
