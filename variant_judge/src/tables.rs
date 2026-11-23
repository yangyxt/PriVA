//! Two small resource tables from JSON files.
//!
//! strchive-table: STRchive's loci file as a table.
//! gene-inheritance: PriVA's condition cache
//! (hpo_condition_mechanism_cache.json.gz) summed per gene: a flag is set when
//! any retained condition of the gene has it; scope review when any condition
//! is kept for review. The inheritance modes are grouped as PriVA groups them
//! (rust/src/acmg_step/gene_mechanism_conditions.rs and
//! acmg_variant_mechanism/variant_condition_masks.rs at dd377a6f).
use crate::gate::read_json;
use crate::io::{create, put, put_str, Res};
use crate::nirvana::plain;
use crate::text::{yes_no, EMPTY};
use clap::Args as ClapArgs;
use serde_json::Value;
use std::collections::{BTreeMap, HashSet};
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

/// Each flag and the inheritance modes that set it.
const MODES: [(&str, &[&str]); 8] = [
    ("has_dominant", &["autosomal_dominant", "autosomal_dominant_maternal_imprinting"]),
    ("has_recessive", &["autosomal_recessive", "pseudoautosomal_recessive"]),
    ("has_x_linked_recessive", &["x_linked_recessive"]),
    ("has_x_linked_dominant", &["x_linked_dominant"]),
    ("has_y_linked", &["y_linked"]),
    ("has_mitochondrial", &["mitochondrial"]),
    ("has_non_monogenic", &["polygenic", "digenic", "oligogenic"]),
    ("has_non_mendelian", &["non_mendelian"]),
];
/// The first six flags are Mendelian, and so is x_linked without a kind.
const MENDELIAN_FLAGS: usize = 6;

pub fn gene_inheritance(a: Args) -> Res<()> {
    let v = read_json(&a.json)?;
    let genes: BTreeMap<&String, &Value> =
        v["genes"].as_object().ok_or("the condition cache has no genes object")?.iter().collect();
    let mut w = create(&a.out)?;
    let mut header = vec!["gene_name"];
    header.extend(MODES.iter().map(|m| m.0));
    header.extend(["has_mendelian", "has_incomplete_penetrance", "has_complete_penetrance", "scope_review_required",
        "conditions"]);
    put_str(&mut w, &header)?;
    for (gene, record) in genes {
        let (mut seen, mut penetrance, mut review, mut n) = (HashSet::new(), HashSet::new(), false, 0);
        for c in record["conditions"].as_object().into_iter().flat_map(|o| o.values()) {
            n += 1;
            let words = |a: &str, b: &str| c[a][b].as_array().into_iter().flatten().filter_map(Value::as_str);
            seen.extend(words("inheritance", "modes"));
            penetrance.extend(words("penetrance", "statuses"));
            review |= c["priva_scope"]["decision"] == "review";
        }
        let flags: Vec<bool> = MODES.iter().map(|(_, modes)| modes.iter().any(|m| seen.contains(m))).collect();
        let mendelian = flags[..MENDELIAN_FLAGS].iter().any(|f| *f) || seen.contains("x_linked");
        let mut row: Vec<String> = vec![gene.to_string()];
        row.extend(flags.iter().map(|f| yes_no(*f).to_string()));
        row.extend([mendelian, penetrance.contains("incomplete"), penetrance.contains("complete"), review]
            .map(|f| yes_no(f).to_string()));
        row.push(n.to_string());
        put(&mut w, &row)?;
    }
    w.flush().map_err(|e| e.to_string())
}
