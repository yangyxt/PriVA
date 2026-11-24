//! ClinVar criteria for SV records (user, 23 November 2026: "PP5 and BP6
//! can be assigned to SVs only matching ClinVar patho/benign records with
//! low rev status. PS3 and BS3 can be assigned to SVs mathing ClinVar
//! patho/benign records with 2star or above rev status").
//!
//! Input: the table of
//!   variant_judge nirvana-query --ids <kept IDs> --fields NIRVANA_FIELDS
//! one row per record, with the ClinVar entries Nirvana gives it as JSON:
//! `listed` (the entries Nirvana lists for a symbolic record, with the
//! share of the longer span the two have in common, reciprocalOverlap) and
//! `own` (the entries at a written-out record's position; isAlleleSpecific
//! marks the ones with the record's own allele).
//!
//! Which entry matches a record:
//!   written-out record  an entry with the record's own allele
//!   symbolic record     an entry of the record's type (a copy-number
//!                       entry without a direction fits a gain or a loss)
//!                       whose reciprocalOverlap is at least
//!                       --min-mutual-overlap (0.8, the same-variant rule
//!                       used for gnomAD-SV sites)
//!   breakend            none (Nirvana gives a breakend no overlap share)
//! Of several matching entries the one with the most review stars decides,
//! then the larger overlap.
//!
//! The criteria follow PriVA (acmg_ps3_bs3_pp5_bp6_reported.py): two stars
//! or more are 'criteria provided, multiple submitters, no conflicts',
//! 'reviewed by expert panel' and 'practice guideline'.
//!   PS3 = 3  classification holds 'Pathogenic' and two stars or more
//!   PP5 = 1  classification holds 'athogenic' otherwise (so 'Likely
//!            pathogenic' is PP5 at any stars, as in PriVA)
//!   BS3 = 3  classification holds 'Benign' and two stars or more
//!   BP6 = 1  classification holds 'enign' otherwise
//! One difference from PriVA, because the user asked for pathogenic and
//! benign records: an entry with conflicting classifications gives no
//! criterion here (in PriVA its text matches 'athogenic' and gives PP5).
use crate::evidence::{stars, type_match};
use crate::io::{create, field, put_str, write_counts, Res, Tsv};
use crate::text::{Tally, EMPTY};
use clap::Args as ClapArgs;
use serde_json::Value;
use std::io::Write;

/// The --fields of the nirvana-query call that writes --nirvana-clinvar.
pub const NIRVANA_FIELDS: &str = "variant_id=id,variant_type=variants.variantType,listed=clinvar,own=variants.clinvar";

#[derive(ClapArgs)]
pub struct Args {
    /// The table of nirvana-query with the columns of NIRVANA_FIELDS
    #[arg(long)]
    pub nirvana_clinvar: String,
    /// Least share of the longer span a listed entry and a symbolic record
    /// have in common (Nirvana's reciprocalOverlap)
    #[arg(long, default_value_t = 0.8)]
    pub min_mutual_overlap: f64,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

pub const COLUMNS: [&str; 13] = ["variant_id", "clinvar_entries", "clinvar_entries_matched", "clinvar_match",
    "clinvar_match_kind", "clinvar_classification", "clinvar_review_status", "clinvar_stars", "clinvar_mutual_overlap",
    "PS3", "BS3", "PP5", "BP6"];

/// PS3, BS3, PP5, BP6 from one entry's classification and stars.
pub fn criteria(classification: &str, stars: u8) -> [u8; 4] {
    if classification.contains("onflicting") {
        return [0; 4];
    }
    let strong = stars >= 2;
    let ps3 = classification.contains("Pathogenic") && strong;
    let pp5 = classification.contains("athogenic") && !ps3;
    let bs3 = classification.contains("Benign") && strong;
    let bp6 = classification.contains("enign") && !bs3;
    [if ps3 { 3 } else { 0 }, if bs3 { 3 } else { 0 }, pp5 as u8, bp6 as u8]
}

fn entries(path: &str, cell: &str) -> Res<Vec<Value>> {
    if cell == EMPTY || cell.is_empty() {
        return Ok(Vec::new());
    }
    let v: Value = serde_json::from_str(cell).map_err(|e| format!("{}: {}", path, e))?;
    // a list of entries, or (several variant objects) a list of such lists
    fn flat(v: Value, out: &mut Vec<Value>) {
        match v {
            Value::Array(a) => a.into_iter().for_each(|x| flat(x, out)),
            Value::Object(_) => out.push(v),
            _ => {}
        }
    }
    let mut out = Vec::new();
    flat(v, &mut out);
    Ok(out)
}

pub fn run(a: Args) -> Res<()> {
    let mut t = Tsv::open(&a.nirvana_clinvar)?;
    let c: Vec<usize> = ["variant_id", "variant_type", "listed", "own"].iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()
        .map_err(|e| format!("{} (write it with --fields {})", e, NIRVANA_FIELDS))?;
    let mut out = create(&a.out)?;
    put_str(&mut out, &COLUMNS)?;
    let mut counts = Tally::default();
    while let Some(row) = t.row()? {
        let record_type = field(&row, c[1]);
        let mut all = 0usize;
        // stars, overlap, name, kind, classification, review status
        let mut matched: Vec<(u8, f64, String, &'static str, String, String)> = Vec::new();
        for (col, own) in [(c[2], false), (c[3], true)] {
            for e in entries(&a.nirvana_clinvar, field(&row, col))? {
                all += 1;
                let overlap = e["reciprocalOverlap"].as_f64();
                let kind = if own {
                    if !e["isAlleleSpecific"].as_bool().unwrap_or(false) { continue }
                    "same_allele"
                } else {
                    let fit = type_match("clinvar", record_type, e["variantType"].as_str().unwrap_or(EMPTY));
                    if !(fit == "same" || fit == "either_direction") || !overlap.is_some_and(|x| x + 1e-9 >= a.min_mutual_overlap) {
                        continue;
                    }
                    "same_type_and_overlap"
                };
                let g = &e["classifications"]["germlineClassification"];
                let review = g["reviewStatus"].as_str().unwrap_or("").to_string();
                let name = match (e["accession"].as_str(), e["version"].as_str()) {
                    (Some(x), Some(v)) => format!("{}.{}", x, v),
                    (Some(x), None) => x.to_string(),
                    _ => EMPTY.to_string(),
                };
                matched.push((stars(&review), overlap.unwrap_or(1.0), name, kind,
                    g["classification"].as_str().unwrap_or("").to_string(), review));
            }
        }
        counts.add("records", 1);
        counts.add("records_with_a_clinvar_entry", (all > 0) as u64);
        let best = matched.iter().max_by(|x, y| x.0.cmp(&y.0).then(x.1.partial_cmp(&y.1).unwrap_or(std::cmp::Ordering::Equal)));
        let mut cells = vec![field(&row, c[0]).to_string(), all.to_string(), matched.len().to_string()];
        match best {
            Some((s, overlap, name, kind, classification, review)) => {
                let k = criteria(classification, *s);
                counts.add("records_with_a_matching_entry", 1);
                counts.add(format!("match:{}", kind), 1);
                for (n, v) in ["PS3", "BS3", "PP5", "BP6"].iter().zip(k) {
                    counts.add(*n, (v > 0) as u64);
                }
                if k == [0; 4] {
                    counts.add("matching_entry_gives_no_criterion", 1);
                }
                let text = |s: &str| if s.is_empty() { EMPTY.to_string() } else { s.replace(['\t', '\n'], " ") };
                cells.extend([name.clone(), kind.to_string(), text(classification), text(review), s.to_string(),
                    if *kind == "same_allele" { EMPTY.to_string() } else { format!("{:.4}", overlap) }]);
                cells.extend(k.iter().map(|v| v.to_string()));
            }
            None => {
                cells.extend(vec![EMPTY.to_string(); 6]);
                cells.extend(vec!["0".to_string(); 4]);
            }
        }
        writeln!(out, "{}", cells.join("\t")).map_err(|e| e.to_string())?;
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut rows = vec![("min_mutual_overlap".to_string(), a.min_mutual_overlap.to_string())];
    for k in ["records", "records_with_a_matching_entry", "PS3", "BS3", "PP5", "BP6"] {
        if !counts.0.contains_key(k) {
            counts.add(k, 0);
        }
    }
    rows.extend(counts.rows());
    write_counts(&a.counts, &rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn criteria_follow_priva() {
        assert_eq!(criteria("Pathogenic", 2), [3, 0, 0, 0]);
        assert_eq!(criteria("Pathogenic/Likely pathogenic", 3), [3, 0, 0, 0]);
        assert_eq!(criteria("Pathogenic", 1), [0, 0, 1, 0]);
        // 'Likely pathogenic' has no capital P: PP5 at any stars, as in PriVA
        assert_eq!(criteria("Likely pathogenic", 3), [0, 0, 1, 0]);
        assert_eq!(criteria("Benign", 2), [0, 3, 0, 0]);
        assert_eq!(criteria("Likely benign", 0), [0, 0, 0, 1]);
        assert_eq!(criteria("Benign/Likely benign", 1), [0, 0, 0, 1]);
        assert_eq!(criteria("Uncertain significance", 3), [0; 4]);
        assert_eq!(criteria("Conflicting classifications of pathogenicity", 1), [0; 4]);
    }

    #[test]
    fn which_entry_matches() {
        let dir = std::env::temp_dir().join(format!("variant_judge_clinvar_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        let entry = |acc: &str, kind: &str, overlap: f64, class: &str, review: &str| format!(
            r#"{{"accession":"{}","version":"2","variantType":"{}","reciprocalOverlap":{},"classifications":{{"germlineClassification":{{"classification":"{}","reviewStatus":"{}"}}}}}}"#,
            acc, kind, overlap, class, review);
        let two = "criteria provided, multiple submitters, no conflicts";
        let one = "criteria provided, single submitter";
        let rows = [
            // S1: a pathogenic loss with enough overlap and two stars; a better-starred benign gain is another type
            format!("S1\tdeletion\t[{},{}]\t.", entry("VCV1", "copy_number_loss", 0.85, "Pathogenic", two),
                entry("VCV2", "copy_number_gain", 0.99, "Benign", "reviewed by expert panel")),
            // S2: the same type but too little overlap
            format!("S2\ttandem_duplication\t[{}]\t.", entry("VCV3", "copy_number_gain", 0.5, "Pathogenic", two)),
            // S3: two matching entries: the one with more stars decides
            format!("S3\tdeletion\t[{},{}]\t.", entry("VCV4", "deletion", 0.95, "Likely benign", one),
                entry("VCV5", "copy_number_loss", 0.81, "Pathogenic", two)),
            // W1: a written-out record: only the entry with its own allele counts
            format!("W1\tdeletion\t.\t[{},{}]", r#"{"accession":"VCV6","version":"1","isAlleleSpecific":true,"classifications":{"germlineClassification":{"classification":"Likely pathogenic","reviewStatus":"criteria provided, single submitter"}}}"#,
                r#"{"accession":"VCV7","version":"1","classifications":{"germlineClassification":{"classification":"Benign","reviewStatus":"practice guideline"}}}"#),
            "N1\tinsertion\t.\t.".to_string(),
        ];
        std::fs::write(f("in.tsv"), format!("variant_id\tvariant_type\tlisted\town\n{}\n", rows.join("\n"))).unwrap();
        run(Args { nirvana_clinvar: f("in.tsv"), min_mutual_overlap: 0.8, out: f("out.tsv"), counts: f("counts.tsv") }).unwrap();
        let text = std::fs::read_to_string(f("out.tsv")).unwrap();
        let row = |id: &str| text.lines().find(|l| l.starts_with(&format!("{}\t", id))).unwrap().to_string();
        assert!(row("S1").starts_with("S1\t2\t1\tVCV1.2\tsame_type_and_overlap\tPathogenic\t") && row("S1").ends_with("\t2\t0.8500\t3\t0\t0\t0"), "{}", row("S1"));
        assert!(row("S2").ends_with("\t1\t0\t.\t.\t.\t.\t.\t.\t0\t0\t0\t0"), "{}", row("S2"));
        assert!(row("S3").contains("\tVCV5.2\t") && row("S3").ends_with("\t3\t0\t0\t0"), "{}", row("S3"));
        assert!(row("W1").contains("\tVCV6.1\tsame_allele\tLikely pathogenic\t") && row("W1").ends_with("\t1\t.\t0\t0\t1\t0"), "{}", row("W1"));
        assert!(row("N1").ends_with("\t0\t0\t.\t.\t.\t.\t.\t.\t0\t0\t0\t0"), "{}", row("N1"));
        let c = std::fs::read_to_string(f("counts.tsv")).unwrap();
        assert!(c.contains("records\t5") && c.contains("PS3\t2") && c.contains("PP5\t1"), "{}", c);
        std::fs::remove_dir_all(&dir).ok();
    }
}
