//! Builds the table of protein domain spans from Ensembl core tables.
//!
//! One output row per protein_feature row, so each copy of a repeated domain
//! keeps its own span. The label follows the rule VEP uses for its DOMAINS
//! field (OutputFactory.pm, VEP 116.3): the display label of the analysis,
//! ':' and the hit name, with whitespace, ';' and '=' replaced by '_'. PriVA's
//! key for a domain is the gene ID, ':' and that label.
//!
//! Needs these tables as <name>.txt.gz in one folder: protein_feature,
//! translation, transcript, gene, analysis, analysis_description,
//! transcript_attrib, attrib_type, interpro.
use crate::io::{create_gz, finish_gz, open, put_str, Res};
use crate::text::{item, write_items, Tally};
use clap::Args as ClapArgs;
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Read};

#[derive(ClapArgs)]
pub struct Args {
    /// Folder with the Ensembl core tables
    #[arg(long)]
    pub tables: String,
    /// Span table to write (.tsv.gz)
    #[arg(long)]
    pub out: String,
    /// Counts and input checksums to write
    #[arg(long)]
    pub counts: String,
    /// Comma-separated sources to leave out; by default those PriVA leaves
    /// out when it collects domains (_NON_DOMAIN_SOURCES)
    #[arg(long, default_value = "PDB-ENSP_mappings,AFDB-ENSP_mappings,MobiDB_lite")]
    pub drop_sources: String,
}

const TABLES: [&str; 9] = ["protein_feature", "translation", "transcript", "gene", "analysis",
    "analysis_description", "transcript_attrib", "attrib_type", "interpro"];
const COLUMNS: [&str; 11] = ["transcript_id", "transcript_version", "gene_id", "protein_id", "source", "domain_id",
    "aa_start", "aa_end", "interpro_ac", "analysis_logic_name", "is_mane_select"];

/// Calls `each` on the fields of every row of a MySQL text dump. A backslash
/// at the line end escapes a newline inside a field; an even run of
/// backslashes does not.
fn rows(path: &str, mut each: impl FnMut(&[&str]) -> Res<()>) -> Res<()> {
    let mut reader = open(path)?;
    let (mut raw, mut held) = (Vec::new(), String::new());
    loop {
        raw.clear();
        if reader.read_until(b'\n', &mut raw).map_err(|e| format!("{}: {}", path, e))? == 0 {
            return Ok(());
        }
        let text = String::from_utf8_lossy(&raw);
        let line = text.trim_end_matches('\n');
        let tail = line.len() - line.trim_end_matches('\\').len();
        if tail % 2 == 1 {
            held.push_str(&line[..line.len() - 1]);
            held.push(' ');
            continue;
        }
        held.push_str(line);
        each(&held.split('\t').collect::<Vec<_>>())?;
        held.clear();
    }
}

fn label_text(s: &str) -> String {
    s.chars().map(|c| if c.is_whitespace() || c == ';' || c == '=' { '_' } else { c }).collect()
}

fn sha256(path: &str) -> Res<String> {
    let mut f = std::fs::File::open(path).map_err(|e| format!("cannot open {}: {}", path, e))?;
    let (mut digest, mut block) = (Sha256::new(), vec![0u8; 1 << 20]);
    loop {
        let n = f.read(&mut block).map_err(|e| format!("{}: {}", path, e))?;
        if n == 0 {
            return Ok(digest.finalize().iter().map(|b| format!("{:02x}", b)).collect());
        }
        digest.update(&block[..n]);
    }
}

pub fn run(a: Args) -> Res<()> {
    let path = |name: &str| format!("{}/{}.txt.gz", a.tables, name);
    for t in TABLES {
        if !std::path::Path::new(&path(t)).exists() {
            return Err(format!("missing table: {}", path(t)));
        }
    }
    let drop: HashSet<&str> = a.drop_sources.split(',').filter(|s| !s.is_empty()).collect();
    let short = |t: &str| format!("a row of {} is too short", t);
    // key column to one value column of a table
    let map = |table: &str, value: usize| -> Res<HashMap<String, String>> {
        let mut m = HashMap::new();
        rows(&path(table), |r| {
            m.insert(r[0].to_string(), r.get(value).ok_or_else(|| short(table))?.to_string());
            Ok(())
        })?;
        Ok(m)
    };
    let label = map("analysis_description", 2)?;
    let logic = map("analysis", 2)?;
    let gene = map("gene", 12)?;
    let code = map("attrib_type", 1)?;
    let mut transcript: HashMap<String, (String, String, String)> = HashMap::new();
    rows(&path("transcript"), |r| {
        if r.len() < 15 {
            return Err(short("transcript"));
        }
        transcript.insert(r[0].into(), (r[13].into(), r[14].into(), gene.get(r[1]).cloned().unwrap_or_default()));
        Ok(())
    })?;
    let mut mane: HashSet<String> = HashSet::new();
    rows(&path("transcript_attrib"), |r| {
        if r.get(1).and_then(|k| code.get(*k)).is_some_and(|c| c == "MANE_Select") {
            mane.insert(r[0].to_string());
        }
        Ok(())
    })?;
    let mut translation: HashMap<String, (String, String)> = HashMap::new();
    rows(&path("translation"), |r| {
        if r.len() < 8 {
            return Err(short("translation"));
        }
        translation.insert(r[0].into(), (r[1].into(), format!("{}.{}", r[6], r[7])));
        Ok(())
    })?;
    let mut interpro: HashMap<String, String> = HashMap::new();
    rows(&path("interpro"), |r| {
        interpro.entry(r.get(1).ok_or_else(|| short("interpro"))?.to_string()).or_insert_with(|| r[0].to_string());
        Ok(())
    })?;

    let (mut kept, mut dropped, mut unlinked) = (Tally::default(), Tally::default(), 0u64);
    let (mut transcripts, mut mane_with_span) = (HashSet::new(), HashSet::new());
    let mut w = create_gz(&a.out)?;
    put_str(&mut w, &COLUMNS)?;
    let none = String::new();
    rows(&path("protein_feature"), |r| {
        let linked = if r.len() < 8 { None } else { translation.get(r[1]) };
        let Some(((key, protein), (enst, version, ensg))) =
            linked.and_then(|t| transcript.get(&t.0).map(|x| (t, x))) else {
            unlinked += 1;
            return Ok(());
        };
        let source = label_text(label.get(r[7]).unwrap_or(&none));
        if drop.contains(source.as_str()) {
            dropped.add(source, 1);
            return Ok(());
        }
        let is_mane = mane.contains(key);
        put_str(&mut w, &[enst, version, ensg, protein, &source, &label_text(r[6]), r[2], r[3],
            interpro.get(r[6]).unwrap_or(&none), logic.get(r[7]).unwrap_or(&none), if is_mane { "1" } else { "0" }])?;
        kept.add(source, 1);
        transcripts.insert(enst.clone());
        if is_mane {
            mane_with_span.insert(enst.clone());
        }
        Ok(())
    })?;
    finish_gz(w)?;
    let sum = |t: &Tally| t.0.values().sum::<u64>();
    let mut items = vec![item("spans_written", sum(&kept)), item("spans_dropped_by_source", sum(&dropped)),
        item("rows_without_transcript", unlinked), item("transcripts_with_a_span", transcripts.len()),
        item("mane_select_transcripts", mane.len()), item("mane_select_with_a_span", mane_with_span.len())];
    items.extend(kept.rows().into_iter().map(|(k, n)| (format!("spans_kept:{}", k), n)));
    items.extend(dropped.rows().into_iter().map(|(k, n)| (format!("spans_dropped:{}", k), n)));
    for t in TABLES {
        items.push((format!("sha256:{}.txt.gz", t), sha256(&path(t))?));
    }
    write_items(&a.counts, &items)
}
