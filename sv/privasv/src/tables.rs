//! A small resource table from a JSON file.
//!
//! strchive-table: STRchive's loci file as a table.
//!
//! The gene-inheritance table (PriVA's condition cache summed per gene) was
//! removed in privasv 0.17.0: each SV x transcript row now takes its own
//! inheritance and penetrance from PriVA's gene-condition hub (src/hub,
//! mechanism-hub; user, 29 November 2026).
use crate::gate::read_json;
use crate::io::{create, put, put_str, Res};
use crate::nirvana::plain;
use crate::text::EMPTY;
use clap::Args as ClapArgs;
use serde_json::Value;
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub json: String,
    #[arg(long)]
    pub out: String,
}

const LOCUS_COLUMNS: [&str; 14] = ["id", "gene", "chrom", "start_hg38", "stop_hg38", "motif_len", "benign_max",
    "intermediate_min", "intermediate_max", "pathogenic_min", "inheritance", "disease",
    "reference_motif_reference_orientation", "pathogenic_motif_reference_orientation"];

pub fn strchive(a: Args) -> Res<()> {
    let v = read_json(&a.json)?;
    let mut w = create(&a.out)?;
    put_str(&mut w, &LOCUS_COLUMNS)?;
    for locus in v.as_array().ok_or("the loci file is not a list")? {
        put(&mut w, &LOCUS_COLUMNS.iter().map(|c| match locus.get(*c).unwrap_or(&Value::Null) {
            Value::Null => EMPTY.to_string(),
            Value::String(s) if s.is_empty() => EMPTY.to_string(),
            Value::Array(l) if l.is_empty() => EMPTY.to_string(),
            Value::Array(l) => l.iter().map(plain).collect::<Vec<_>>().join(","),
            other => plain(other).replace('\t', " "),
        }).collect::<Vec<_>>())?;
    }
    w.flush().map_err(|e| e.to_string())
}
