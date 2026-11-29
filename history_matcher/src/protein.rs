//! `protein-change-cache` (0.2.0, 29 November 2026, for PS1 and PM5 of SV
//! rows; user: "PS1 and PM5 also needs some evaluations", "Yes, build
//! them"): the confident pathogenic large ClinVar records (the ones
//! ClinVar's VCF lacks, so PriVA's VEP annotation never saw them), each with
//! the protein change nmd_projector 0.10.0 projects for it, in the 13
//! columns of PriVA's PM5 index (`priva clinvar-pm5-index`), so that privasv
//! acmg-criteria reads them beside PriVA's own index.
//!
//! | Column | Written from |
//! |---|---|
//! | transcript | transcript_id without its version |
//! | protein_position, hgvsp, consequence | hgvsp_position, hgvsp, hgvsp_consequence |
//! | nmd | NMD_escaping_variant when nmd_projector's decay is escapes |
//! | symbol | gene_name |
//! | hgvsc | the transcript with its version, then `:` (no c. text) |
//! | chrom, pos, ref, alt | the record: chrom, pos, `.`, its notation |
//! | clnsig, clnrevstat | ClinVar's summary table, in the VCF's spelling |
//! | clinvar_id, end | extra: the ClinVar VariationID and the record's end |
//!
//! "Confident" is PriVA's rule (`confident_pathogenic`): the classification
//! holds `Pathogenic` with two stars or more, or is exactly
//! `Likely_pathogenic` with three or more. The summary's spaces become the
//! VCF's underscores before the rule is applied. A row without an HGVSp is
//! left out, as PriVA's index builder leaves out a CSQ entry without one.
use crate::effect::stable;
use crate::table::{open_in, open_out, write_counts, Header};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};

/// The columns written: PriVA's 13, then the ClinVar VariationID and the end.
pub const COLUMNS: [&str; 15] = ["transcript", "protein_position", "hgvsp", "consequence", "nmd", "symbol",
    "hgvsc", "chrom", "pos", "ref", "alt", "clnsig", "clnrevstat", "clinvar_id", "end"];

/// PriVA's review stars (VCF spelling).
pub fn review_stars(status: &str) -> i64 {
    match status {
        "practice_guideline" => 4,
        "reviewed_by_expert_panel" => 3,
        "criteria_provided,_multiple_submitters,_no_conflicts" => 2,
        _ => 0,
    }
}

/// PriVA's `confident_pathogenic` (VCF spelling).
pub fn confident_pathogenic(clnsig: &str, clnrevstat: &str) -> bool {
    let stars = review_stars(clnrevstat);
    (clnsig.contains("Pathogenic") && stars >= 2) || (clnsig == "Likely_pathogenic" && stars >= 3)
}

/// ClinVar's summary-table text in the VCF's spelling (spaces to underscores).
pub fn vcf_spelling(text: &str) -> String {
    text.trim().replace(' ', "_")
}

pub struct Args<'a> {
    pub tables: &'a [String],
    pub summary: &'a str,
    pub transcripts: Option<&'a str>,
    pub out: &'a str,
    pub counts: &'a str,
}

pub fn build(a: &Args) -> Result<(), String> {
    let wanted: Option<HashSet<String>> = match a.transcripts {
        Some(p) => {
            let mut set = HashSet::new();
            for line in open_in(p).map_err(|e| e.to_string())?.lines() {
                let line = line.map_err(|e| e.to_string())?;
                if !line.trim().is_empty() {
                    set.insert(stable(line.trim()).to_string());
                }
            }
            Some(set)
        }
        None => None,
    };
    // ClinVar VariationID -> (classification, review status), GRCh38 rows,
    // in the VCF's spelling; the first row of a VariationID counts
    let mut class: HashMap<String, (String, String)> = HashMap::new();
    let mut lines = open_in(a.summary).map_err(|e| e.to_string())?.lines();
    let head = lines.next().ok_or("empty summary table")?.map_err(|e| e.to_string())?;
    let h = Header::parse(head.trim_start_matches('#'), a.summary, &["ClinicalSignificance", "ReviewStatus",
        "Assembly", "VariationID"])?;
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        if h.get(&f, "Assembly") != "GRCh38" {
            continue;
        }
        class.entry(h.get(&f, "VariationID").to_string()).or_insert_with(|| {
            (vcf_spelling(h.get(&f, "ClinicalSignificance")), vcf_spelling(h.get(&f, "ReviewStatus")))
        });
    }
    let needed = ["variant_id", "chrom", "pos", "end", "notation", "transcript_id", "gene_name", "decay", "hgvsp",
        "hgvsp_consequence", "hgvsp_position"];
    let mut out = open_out(a.out).map_err(|e| e.to_string())?;
    writeln!(out, "{}", COLUMNS.join("\t")).map_err(|e| e.to_string())?;
    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    let mut add = |k: String| *counts.entry(k).or_default() += 1;
    for table in a.tables {
        let mut lines = open_in(table).map_err(|e| e.to_string())?.lines();
        let head = lines.next().ok_or("empty nmd_projector table")?.map_err(|e| e.to_string())?;
        let q = Header::parse(&head, table, &needed)
            .map_err(|e| format!("{e} (nmd_projector 0.10.0 or later writes the hgvsp columns)"))?;
        for line in lines {
            let line = line.map_err(|e| e.to_string())?;
            let f: Vec<&str> = line.split('\t').collect();
            add("rows_read".into());
            let tx = q.get(&f, "transcript_id");
            if wanted.as_ref().is_some_and(|w| !w.contains(stable(tx))) {
                continue;
            }
            let (hgvsp, consequence, position) =
                (q.get(&f, "hgvsp"), q.get(&f, "hgvsp_consequence"), q.get(&f, "hgvsp_position"));
            if consequence == "." || consequence.is_empty() {
                continue;
            }
            add(format!("rows_with_a_protein_change:{consequence}"));
            if hgvsp == "." || hgvsp.is_empty() || position == "." || position.is_empty() {
                add("left_out_without_hgvsp".into());
                continue;
            }
            let id = q.get(&f, "variant_id");
            let Some((clnsig, review)) = class.get(id) else {
                add("left_out_not_in_the_summary_table".into());
                continue;
            };
            if !confident_pathogenic(clnsig, review) {
                add("left_out_not_confident_pathogenic".into());
                continue;
            }
            let nmd = if q.get(&f, "decay") == "escapes" { "NMD_escaping_variant" } else { "" };
            writeln!(out, "{}\t{position}\t{hgvsp}\t{consequence}\t{nmd}\t{}\t{tx}:\t{}\t{}\t.\t{}\t{clnsig}\t{review}\t{id}\t{}",
                stable(tx), q.get(&f, "gene_name"), q.get(&f, "chrom"), q.get(&f, "pos"), q.get(&f, "notation"),
                q.get(&f, "end"))
            .map_err(|e| e.to_string())?;
            add(format!("rows_written:{consequence}"));
            add("rows_written".into());
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut items: Vec<(String, String)> = vec![("summary_records_grch38".into(), class.len().to_string())];
    items.extend(counts.into_iter().map(|(k, v)| (k, v.to_string())));
    write_counts(a.counts, &items).map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn priva_confidence_in_the_vcf_spelling() {
        let r = |c: &str, s: &str| confident_pathogenic(&vcf_spelling(c), &vcf_spelling(s));
        assert!(r("Pathogenic", "criteria provided, multiple submitters, no conflicts"));
        assert!(r("Pathogenic/Likely pathogenic", "reviewed by expert panel"));
        assert!(!r("Likely pathogenic", "criteria provided, multiple submitters, no conflicts"));
        assert!(r("Likely pathogenic", "reviewed by expert panel"));
        assert!(!r("Pathogenic", "criteria provided, single submitter"));
        assert!(!r("Conflicting classifications of pathogenicity", "criteria provided, conflicting classifications"));
    }
}
