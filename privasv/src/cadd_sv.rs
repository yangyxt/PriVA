//! CADD-SV v2.0 for SV records: the interval CADD-SV scores for each record,
//! the reading of CADD-SV's output, and PP3 and BP4 from its PHRED
//! (29 November 2026).
//!
//! The user, 29 November 2026: "The CADD-SV running can be a isolated nextflow
//! task, but the BP4 and PP3 matching and parsing from CADD-SV output should be
//! integrated into PriVA-SV rust bin." So:
//!   cadd-sv-input   (this module) turns each listed record of a cohort VCF
//!                   into the interval CADD-SV scores, and writes CADD-SV's
//!                   input BED and a table of every listed record's interval,
//!                   type, size and status;
//!   CADD_SV         (Nextflow, modules/cadd_sv.nf) only runs CADD-SV on the
//!                   BED;
//!   acmg-criteria   reads both tables (--cadd-sv-records, --cadd-sv-scores),
//!                   matches each record's PHRED by its interval and type
//!                   (`CaddSv`), and judges PP3 and BP4 per row (`judge`).
//!
//! The interval. CADD-SV v2.0 (Kircher lab, MIT licence; bioconda caddsv
//! 2.0.4; coordinate scoring only) takes deletions, duplications, insertions
//! and inversions of 50 bases or more on chromosomes 1-22, X and Y as BED
//! intervals (0-based start, end) with a type; an insertion is the one base
//! after its insertion point, as in CADD-SV's own example. From a record:
//!   - symbolic <DEL>, <DUP>, <DUP:TANDEM>, <INV>: start POS, end END;
//!     <INS>: the base after POS; size |SVLEN|, else END - POS;
//!   - written out: the type is SVTYPE when it is DEL, DUP, INS or INV, else
//!     the longer allele (ALT: insertion, REF: deletion); a deletion or an
//!     inversion covers the REF bases after the first when both alleles share
//!     it, else every REF base; a duplication the ALT bases after POS; size
//!     |SVLEN|, else the allele length difference (an inversion: its
//!     interval);
//!   - an insertion of unknown size (ALT holding a run of five N, DRAGEN's
//!     incomplete assembly, without SVLEN; or <INS> without SVLEN) is scored
//!     at its insertion point: scored_insertion_size_unknown;
//!   - not scored: breakends (CADD-SV has no breakend type), other
//!     chromosomes, other types, under 50 bases, an empty interval, and an
//!     interval that starts at a chromosome's first base (CADD-SV 2.0.4's
//!     bedtools flank writes no upstream flank for it and its last step
//!     stops: HGSC job 1568626, 29 November 2026).
//! Records with the same interval and type are scored once. CADD-SV's output
//! keeps each input line's chrom, start, end and type, so the match is exact.
//!
//! PP3 and BP4 (user, 29 November 2026: "Yes, with the gate"; that night:
//! "I guess for PriVA-SV , PP3 and BP4 should not consider PVS1", privasv
//! 0.19.0): supporting strength (1) at the cutoffs of `CUTOFFS`, on a row
//! that changes the transcript's protein, whatever its PVS1, because the
//! calibration's truth set holds coding SVs only. The protein comes from the
//! consequence tree of acmg-criteria: changed (a new stop codon, an in-frame
//! change, a stop codon lost or read through, no stop codon left, a lost
//! start codon, the whole transcript deleted, no normal message), unchanged,
//! or not judged ('.'). PP3 when the PHRED is at or above the PP3 cutoff of
//! the record's type and size, BP4 when it is below the BP4 cutoff. A row
//! read the most benign way (an incomplete insertion) gets no BP4, as it gets
//! no BP3: its criteria are a floor. Values: 1 met, 0 not met, '.' not
//! assessed.
use crate::io::{create, open, put_str, read_ids, Res};
use crate::join::Table;
use crate::text::{item, write_items, Tally, EMPTY};
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct InputArgs {
    /// Cohort VCF (plain or gzip)
    #[arg(long)]
    pub vcf: String,
    /// IDs of the records to score, one per line (the frequency filter's kept IDs)
    #[arg(long)]
    pub ids: String,
    /// CADD-SV's input: chrom, start, end, type; one line per interval and type
    #[arg(long)]
    pub bed: String,
    /// Every listed record found in the VCF: its interval, type, size and status
    #[arg(long)]
    pub records: String,
    #[arg(long)]
    pub counts: String,
}

/// The columns of the records table cadd-sv-input writes.
pub const RECORD_COLUMNS: [&str; 7] =
    ["variant_id", "chrom", "cadd_sv_start", "cadd_sv_end", "cadd_sv_type", "size", "cadd_sv_status"];
const TYPES: [&str; 4] = ["DEL", "DUP", "INS", "INV"];
const MIN_SIZE: i64 = 50;

/// One cutoff row: PP3 when the PHRED is at least `pp3`, BP4 when it is
/// below `bp4`; None: no cutoff reached supporting strength.
pub struct Cutoff {
    pub sv_type: &'static str,
    pub from: i64,
    pub to: i64,
    pub pp3: Option<f64>,
    pub bp4: Option<f64>,
}

/// Supporting-strength cutoffs from the calibration of 29 November 2026 (HGSC
/// job 1568633; caches/CADD_SV_v2.0/CADD_SV_Calibration_Candidates.tsv, method
/// local, comparison benign_and_common): ClinVar pathogenic or likely
/// pathogenic SVs against ClinVar benign or likely benign and common
/// gnomAD-SV SVs (allele frequency 1% or more), all overlapping a MANE Select
/// coding exon, sizes [from, to) in bases. The local rule: the likelihood
/// ratio of everything beyond the cutoff reaches 2.08 (PP3; at most 0.48 for
/// BP4) by its 95% bound, and so does every local window beyond it (at least
/// 10 positions of the opposing class). The user picked these on 29 November
/// 2026. DUP 50-499: the calibration gave BP4 below 5 and PP3 from 4, which
/// overlap; BP4 is taken below 4 so a PHRED never meets both. Not listed, so
/// never PP3 or BP4: inversions (22 pathogenic, no benign), insertions of 500
/// bases or more (3 pathogenic), insertions of unknown size, and SVs of 1 Mb
/// or more (not scored in the calibration; no TruPath kept record is that
/// large).
pub const CUTOFFS: [Cutoff; 9] = [
    Cutoff { sv_type: "DEL", from: 50, to: 500, pp3: Some(5.0), bp4: Some(4.0) },
    Cutoff { sv_type: "DEL", from: 500, to: 5_000, pp3: Some(10.0), bp4: Some(4.0) },
    Cutoff { sv_type: "DEL", from: 5_000, to: 50_000, pp3: Some(8.0), bp4: Some(4.0) },
    Cutoff { sv_type: "DEL", from: 50_000, to: 1_000_000, pp3: Some(10.0), bp4: Some(3.0) },
    Cutoff { sv_type: "DUP", from: 50, to: 500, pp3: Some(4.0), bp4: Some(4.0) },
    Cutoff { sv_type: "DUP", from: 500, to: 5_000, pp3: None, bp4: Some(4.0) },
    Cutoff { sv_type: "DUP", from: 5_000, to: 50_000, pp3: Some(10.0), bp4: Some(3.0) },
    Cutoff { sv_type: "DUP", from: 50_000, to: 1_000_000, pp3: Some(13.0), bp4: Some(3.0) },
    Cutoff { sv_type: "INS", from: 50, to: 500, pp3: Some(16.0), bp4: Some(11.0) },
];

/// The cutoff row of a type and size, if any.
pub fn cutoff(sv_type: &str, size: i64) -> Option<&'static Cutoff> {
    CUTOFFS.iter().find(|c| c.sv_type == sv_type && size >= c.from && size < c.to)
}

/// A record's CADD-SV interval: start and end are BED coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct Interval {
    pub chrom: String,
    pub start: Option<i64>,
    pub end: Option<i64>,
    pub sv_type: String,
    pub size: Option<i64>,
    pub status: &'static str,
}

fn scored_chrom(chrom: &str) -> bool {
    let c = chrom.trim_start_matches("chr");
    c == "X" || c == "Y" || c.parse::<u8>().map_or(false, |n| (1..=22).contains(&n))
}

/// The interval CADD-SV scores for one VCF record (see the module notes).
pub fn interval(chrom: &str, pos: i64, reference: &str, alt: &str, svtype: Option<&str>, svlen: Option<&str>,
    end: Option<&str>) -> Interval {
    let chrom = if chrom.starts_with("chr") { chrom.to_string() } else { format!("chr{}", chrom) };
    let svlen = svlen.and_then(|v| v.split(',').next()).and_then(|v| v.trim().parse::<i64>().ok()).map(i64::abs);
    let svtype = svtype.unwrap_or("");
    let mut iv = Interval { chrom, start: None, end: None, sv_type: String::new(), size: None, status: "" };
    if svtype == "BND" || alt.contains('[') || alt.contains(']') {
        iv.status = "not_scored_breakend";
        return iv;
    }
    let mut incomplete = false;
    if alt.starts_with('<') {
        let ty = alt.trim_start_matches('<').split(|c| c == '>' || c == ':').next().unwrap_or("").to_string();
        if ty == "INS" {
            iv.start = Some(pos);
            iv.end = Some(pos + 1);
            iv.size = svlen;
            incomplete = svlen.is_none();
        } else {
            let e = end.and_then(|v| v.trim().parse::<i64>().ok()).unwrap_or(pos);
            iv.start = Some(pos);
            iv.end = Some(e);
            iv.size = Some(svlen.unwrap_or(e - pos));
        }
        iv.sv_type = ty;
    } else {
        let (r, a) = (reference.len() as i64, alt.len() as i64);
        let ty = if TYPES.contains(&svtype) { svtype.to_string() } else if a > r { "INS".into() } else { "DEL".into() };
        let shared = !reference.is_empty() && reference.as_bytes().first() == alt.as_bytes().first();
        match ty.as_str() {
            "INS" => {
                iv.start = Some(pos);
                iv.end = Some(pos + 1);
                if svlen.is_some() {
                    iv.size = svlen;
                } else if alt.contains("NNNNN") {
                    incomplete = true;
                } else {
                    iv.size = Some(a - r);
                }
            }
            "DUP" => {
                iv.start = Some(pos);
                iv.end = Some(pos + a - r);
                iv.size = Some(svlen.unwrap_or(a - r));
            }
            _ => {
                let (s, e) = (if shared { pos } else { pos - 1 }, pos + r - 1);
                iv.start = Some(s);
                iv.end = Some(e);
                iv.size = Some(svlen.unwrap_or(if ty == "INV" { e - s } else { r - a }));
            }
        }
        iv.sv_type = ty;
    }
    let (start, stop) = (iv.start.unwrap_or(0), iv.end.unwrap_or(0));
    iv.status = if !scored_chrom(&iv.chrom) {
        "not_scored_chromosome"
    } else if !TYPES.contains(&iv.sv_type.as_str()) {
        "not_scored_type"
    } else if incomplete {
        "scored_insertion_size_unknown"
    } else if iv.size.map_or(true, |s| s < MIN_SIZE) {
        "not_scored_under_50_bases"
    } else if stop <= start {
        "not_scored_empty_interval"
    } else if start < 1 {
        "not_scored_chromosome_start"
    } else {
        "scored"
    };
    iv
}

fn text(v: Option<i64>) -> String {
    v.map_or(EMPTY.to_string(), |x| x.to_string())
}

/// cadd-sv-input: CADD-SV's input BED and the records table.
pub fn run_input(a: InputArgs) -> Res<()> {
    let listed = read_ids(&a.ids)?;
    let mut vcf = Vcf::open(&a.vcf)?;
    let (mut seen, mut counts) = (HashSet::new(), Tally::default());
    let mut bed: BTreeSet<(String, i64, i64, String)> = BTreeSet::new();
    let mut w = create(&a.records)?;
    put_str(&mut w, &RECORD_COLUMNS)?;
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        let id = r.id();
        if !listed.contains(&id) {
            continue;
        }
        if !seen.insert(id.clone()) {
            counts.add("listed_ids_met_again_in_the_file", 1);
            continue;
        }
        let pos: i64 = r.f[1].parse().map_err(|_| format!("{}: POS of {} is not a number", a.vcf, id))?;
        let iv = interval(r.chrom(), pos, r.reference(), r.alt(), r.info("SVTYPE"), r.info("SVLEN"), r.info("END"));
        let ty = if iv.sv_type.is_empty() { EMPTY } else { iv.sv_type.as_str() };
        put_str(&mut w, &[&id, &iv.chrom, &text(iv.start), &text(iv.end), ty, &text(iv.size), iv.status])?;
        counts.add(format!("status:{}", iv.status), 1);
        if iv.status.starts_with("scored") {
            counts.add(format!("scored_type:{}", iv.sv_type), 1);
            bed.insert((iv.chrom.clone(), iv.start.unwrap_or(0), iv.end.unwrap_or(0), iv.sv_type.clone()));
        }
    }
    w.flush().map_err(|e| e.to_string())?;
    let mut b = create(&a.bed)?;
    for (c, s, e, t) in &bed {
        put_str(&mut b, &[c, &s.to_string(), &e.to_string(), t])?;
    }
    b.flush().map_err(|e| e.to_string())?;
    let mut items = vec![item("records_listed", listed.len()), item("listed_ids_not_in_file", listed.len() - seen.len()),
        item("intervals_sent", bed.len())];
    items.extend(counts.rows());
    write_items(&a.counts, &items)
}

/// CADD-SV's PHRED (as written, and as a number) per interval key.
pub struct Scores(HashMap<(String, i64, i64, String), (String, f64)>);

impl Scores {
    /// CADD-SV's score table (`scored/<name>_score.tsv`, plain or gzip): '##'
    /// lines, a '#chr' header naming the columns, then one line per interval.
    /// An empty file (no interval sent) gives no scores.
    pub fn read(path: &str) -> Res<Scores> {
        let mut map = HashMap::new();
        let mut cols: Option<[usize; 5]> = None;
        for line in open(path)?.lines() {
            let line = line.map_err(|e| format!("{}: {}", path, e))?;
            if line.is_empty() || line.starts_with("##") {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if line.starts_with("#chr") {
                let find = |n: &str| f.iter().position(|x| *x == n).ok_or(format!("{}: no {} column", path, n));
                cols = Some([find("#chr")?, find("start")?, find("end")?, find("type")?, find("CADD-SV_PHRED")?]);
                continue;
            }
            let c = cols.ok_or(format!("{}: a score line before the #chr header", path))?;
            let get = |i: usize| f.get(c[i]).copied().ok_or(format!("{}: a line with too few columns", path));
            let number = |i: usize| -> Res<i64> {
                get(i)?.parse::<i64>().map_err(|_| format!("{}: {} is not a whole number", path, get(i).unwrap_or("")))
            };
            let phred_text = get(4)?;
            let phred = phred_text.parse::<f64>().map_err(|_| format!("{}: PHRED {} is not a number", path, phred_text))?;
            map.insert((get(0)?.to_string(), number(1)?, number(2)?, get(3)?.to_string()), (phred_text.to_string(), phred));
        }
        Ok(Scores(map))
    }
}

/// A record's CADD-SV result.
#[derive(Debug, Clone, PartialEq)]
pub struct Found {
    pub status: String,
    pub sv_type: String,
    pub size: Option<i64>,
    pub phred: Option<(String, f64)>,
}

/// The records table of cadd-sv-input with CADD-SV's PHRED of each record.
pub struct CaddSv {
    found: HashMap<String, Found>,
    pub records: usize,
    pub intervals_scored: usize,
}

impl CaddSv {
    /// Read both tables; only the records in `wanted` are kept.
    pub fn read(records: &str, scores: &str, wanted: &HashSet<String>) -> Res<CaddSv> {
        let scores = Scores::read(scores)?;
        let mut t = Table::open(records, &RECORD_COLUMNS)?;
        let at: Vec<usize> = t.cols(&RECORD_COLUMNS);
        let mut found = HashMap::new();
        let mut n = 0;
        while let Some(f) = t.next()? {
            n += 1;
            if !wanted.contains(&f[at[0]]) {
                continue;
            }
            let (status, sv_type) = (f[at[6]].clone(), f[at[4]].clone());
            let mut x = Found { status, sv_type, size: f[at[5]].parse().ok(), phred: None };
            if x.status.starts_with("scored") {
                let key = (f[at[1]].clone(), f[at[2]].parse().unwrap_or(-1), f[at[3]].parse().unwrap_or(-1), f[at[4]].clone());
                match scores.0.get(&key) {
                    Some(p) => x.phred = Some(p.clone()),
                    None => x.status = "not_in_cadd_sv_output".to_string(),
                }
            }
            found.insert(f[at[0]].clone(), x);
        }
        Ok(CaddSv { found, records: n, intervals_scored: scores.0.len() })
    }

    pub fn get(&self, variant_id: &str) -> Found {
        self.found.get(variant_id).cloned().unwrap_or(Found { status: "not_in_cadd_sv_records".into(), sv_type: String::new(),
            size: None, phred: None })
    }
}

/// PP3 and BP4 of one row.
#[derive(Debug, Clone, PartialEq)]
pub struct Judged {
    pub status: String,
    pub phred: String,
    pub pp3: Option<i64>,
    pub bp4: Option<i64>,
    pub reason: String,
}

fn status_words(status: &str) -> &'static str {
    match status {
        "not_scored_breakend" => "breakend: CADD-SV has no breakend type",
        "not_scored_chromosome" => "a chromosome CADD-SV does not score",
        "not_scored_type" => "an SV type CADD-SV does not score",
        "not_scored_under_50_bases" => "under 50 bases",
        "not_scored_empty_interval" => "an empty interval",
        "not_scored_chromosome_start" => "starts at a chromosome's first base, which CADD-SV cannot score",
        "not_in_cadd_sv_output" => "its interval is missing from CADD-SV's output",
        "not_in_cadd_sv_records" => "the record is not in the CADD-SV records table",
        _ => "not scored by CADD-SV",
    }
}

fn range(c: &Cutoff) -> String {
    format!("{} {}-{}", c.sv_type, c.from, c.to - 1)
}

/// PP3 and BP4 of one row (see the module notes): `protein` is the row's
/// protein from the consequence tree (Some(true): changed, Some(false):
/// unchanged, None: not judged), `most_benign` whether it is an incomplete
/// insertion read the most benign way. PVS1 is not read.
pub fn judge(found: &Found, protein: Option<bool>, most_benign: bool) -> Judged {
    let phred = found.phred.as_ref().map_or(EMPTY.to_string(), |p| p.0.clone());
    let out = |pp3: Option<i64>, bp4: Option<i64>, reason: String| Judged { status: found.status.clone(), phred: phred.clone(),
        pp3, bp4, reason };
    let value = match (&found.phred, found.status.starts_with("scored")) {
        (Some((_, v)), true) => *v,
        _ => return out(None, None, format!("no CADD-SV score: {}", status_words(&found.status))),
    };
    match protein {
        None => return out(None, None, "protein change not judged".into()),
        Some(false) => return out(Some(0), Some(0), "no protein change".into()),
        Some(true) => {}
    }
    let c = match found.size.and_then(|s| cutoff(&found.sv_type, s)) {
        Some(c) => c,
        None => {
            let what = match found.size {
                Some(s) => format!("{} of {} bases", found.sv_type, s),
                None => format!("{} of unknown size", found.sv_type),
            };
            return out(None, None, format!("no calibrated cutoff for {}", what));
        }
    };
    let pp3 = c.pp3.is_some_and(|t| value >= t);
    let bp4 = c.bp4.is_some_and(|t| value < t);
    let bp4_value = if most_benign { None } else { Some(bp4 as i64) };
    let mut reason = match (pp3, bp4) {
        (true, _) => format!("PHRED {} at or above the PP3 cutoff {} ({})", phred, c.pp3.unwrap_or(0.0), range(c)),
        (false, true) => format!("PHRED {} below the BP4 cutoff {} ({})", phred, c.bp4.unwrap_or(0.0), range(c)),
        (false, false) => match (c.pp3, c.bp4) {
            (Some(p), Some(b)) => format!("PHRED {} between the BP4 cutoff {} and the PP3 cutoff {} ({})", phred, b, p, range(c)),
            (None, Some(b)) => format!("PHRED {} not below the BP4 cutoff {}; no PP3 cutoff for {}", phred, b, range(c)),
            (Some(p), None) => format!("PHRED {} below the PP3 cutoff {}; no BP4 cutoff for {}", phred, p, range(c)),
            (None, None) => format!("no cutoff for {}", range(c)),
        },
    };
    if most_benign {
        reason.push_str("; BP4 not assessed: an incomplete insertion read the most benign way (a lower bound)");
    }
    out(Some(pp3 as i64), bp4_value, reason)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn iv(chrom: &str, pos: i64, r: &str, a: &str, info: &[(&str, &str)]) -> Interval {
        let get = |k: &str| info.iter().find(|(x, _)| *x == k).map(|(_, v)| *v);
        interval(chrom, pos, r, a, get("SVTYPE"), get("SVLEN"), get("END"))
    }

    #[test]
    fn symbolic_records() {
        let d = iv("chr1", 1000, "N", "<DEL>", &[("SVTYPE", "DEL"), ("END", "1600"), ("SVLEN", "-600")]);
        assert_eq!((d.start, d.end, d.size, d.status, d.sv_type.as_str()), (Some(1000), Some(1600), Some(600), "scored", "DEL"));
        let t = iv("chr2", 500, "N", "<DUP:TANDEM>", &[("SVTYPE", "DUP"), ("END", "900")]);
        assert_eq!((t.sv_type.as_str(), t.size, t.status), ("DUP", Some(400), "scored"));
        let i = iv("chr3", 70, "N", "<INS>", &[("SVTYPE", "INS")]);
        assert_eq!((i.start, i.end, i.size, i.status), (Some(70), Some(71), None, "scored_insertion_size_unknown"));
        let v = iv("chr4", 100, "N", "<INV>", &[("SVTYPE", "INV"), ("END", "130")]);
        assert_eq!(v.status, "not_scored_under_50_bases");
    }

    #[test]
    fn written_out_records() {
        let shared = format!("A{}", "C".repeat(60));
        let d = iv("1", 2000, &shared, "A", &[]);
        assert_eq!((d.chrom.as_str(), d.start, d.end, d.size, d.status), ("chr1", Some(2000), Some(2060), Some(60), "scored"));
        let delins = iv("chr1", 3000, &"G".repeat(80), "TT", &[]);
        assert_eq!((delins.start, delins.end, delins.size, delins.sv_type.as_str()), (Some(2999), Some(3079), Some(78), "DEL"));
        let ins = iv("chr1", 4000, "A", &format!("A{}", "T".repeat(70)), &[("SVTYPE", "INS")]);
        assert_eq!((ins.start, ins.end, ins.size, ins.status), (Some(4000), Some(4001), Some(70), "scored"));
        let incomplete = iv("chr1", 5000, "A", "ATTTNNNNNGGG", &[("SVTYPE", "INS")]);
        assert_eq!((incomplete.size, incomplete.status), (None, "scored_insertion_size_unknown"));
        let dup = iv("chr1", 6000, "A", &format!("A{}", "G".repeat(55)), &[("SVTYPE", "DUP")]);
        assert_eq!((dup.start, dup.end, dup.size, dup.status), (Some(6000), Some(6055), Some(55), "scored"));
    }

    #[test]
    fn records_not_scored() {
        assert_eq!(iv("chr1", 10, "N", "N[chr2:100[", &[("SVTYPE", "BND")]).status, "not_scored_breakend");
        assert_eq!(iv("chrM", 10, "N", "<DEL>", &[("END", "500")]).status, "not_scored_chromosome");
        assert_eq!(iv("chr1", 10, "N", "<CNV>", &[("END", "500")]).status, "not_scored_type");
        assert_eq!(iv("chr1", 10, &"A".repeat(20), "A", &[]).status, "not_scored_under_50_bases");
        // a written-out deletion whose first REF base is the chromosome's first base
        let edge = iv("chr16", 1, &"A".repeat(200), "C", &[]);
        assert_eq!((edge.start, edge.status), (Some(0), "not_scored_chromosome_start"));
        let empty = iv("chr1", 100, "A", "A", &[("SVTYPE", "DUP"), ("SVLEN", "80")]);
        assert_eq!(empty.status, "not_scored_empty_interval");
    }

    #[test]
    fn cutoffs_by_type_and_size() {
        assert_eq!(cutoff("DEL", 50).map(|c| c.pp3), Some(Some(5.0)));
        assert_eq!(cutoff("DEL", 499).map(|c| c.bp4), Some(Some(4.0)));
        assert_eq!(cutoff("DEL", 500).map(|c| c.pp3), Some(Some(10.0)));
        assert_eq!(cutoff("DUP", 1000).map(|c| c.pp3), Some(None));
        assert!(cutoff("DEL", 1_000_000).is_none());
        assert!(cutoff("INS", 500).is_none());
        assert!(cutoff("INV", 600).is_none());
        // no PHRED may meet both PP3 and BP4
        for c in &CUTOFFS {
            if let (Some(p), Some(b)) = (c.pp3, c.bp4) {
                assert!(b <= p, "{} {}", c.sv_type, c.from);
            }
        }
    }

    fn found(sv_type: &str, size: Option<i64>, phred: f64) -> Found {
        Found { status: "scored".into(), sv_type: sv_type.into(), size, phred: Some((phred.to_string(), phred)) }
    }

    #[test]
    fn pp3_and_bp4_on_rows_that_change_the_protein() {
        let j = judge(&found("DEL", Some(200), 7.5), Some(true), false);
        assert_eq!((j.pp3, j.bp4), (Some(1), Some(0)));
        let j = judge(&found("DEL", Some(200), 3.2), Some(true), false);
        assert_eq!((j.pp3, j.bp4), (Some(0), Some(1)));
        let j = judge(&found("DEL", Some(200), 4.5), Some(true), false);
        assert_eq!((j.pp3, j.bp4), (Some(0), Some(0)));
        assert!(j.reason.starts_with("PHRED 4.5 between"));
        // the protein: unchanged, or not judged by the consequence tree
        let j = judge(&found("DEL", Some(200), 1.0), Some(false), false);
        assert_eq!((j.pp3, j.bp4, j.reason.as_str()), (Some(0), Some(0), "no protein change"));
        let j = judge(&found("DEL", Some(200), 30.0), None, false);
        assert_eq!((j.pp3, j.bp4, j.reason.as_str()), (None, None, "protein change not judged"));
        // no cutoff: inversions, large insertions, unknown sizes
        assert_eq!(judge(&found("INV", Some(600), 30.0), Some(true), false).pp3, None);
        assert_eq!(judge(&found("INS", None, 30.0), Some(true), false).pp3, None);
        // a class without a PP3 cutoff still gives BP4
        let j = judge(&found("DUP", Some(1000), 2.0), Some(true), false);
        assert_eq!((j.pp3, j.bp4), (Some(0), Some(1)));
        // read the most benign way: never BP4
        let j = judge(&found("INS", Some(100), 2.0), Some(true), true);
        assert_eq!((j.pp3, j.bp4), (Some(0), None));
        // not scored
        let none = Found { status: "not_scored_breakend".into(), sv_type: String::new(), size: None, phred: None };
        let j = judge(&none, Some(true), false);
        assert_eq!((j.pp3, j.bp4, j.phred.as_str()), (None, None, "."));
    }
}
