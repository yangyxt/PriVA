//! Turns gnomAD-SV v4.1 sites into AnnotSV user files, one per SV type.
//!
//! Input: the gnomAD-SV v4.1 site table that AnnotSV's annotation bundle
//! ships (Users/GRCh38/SVincludedInFt/gnomad.v4.1.sv.non_neuro_controls.
//! sites.formatted.sorted.bed.sauv, one site per line) and its header file
//! (...sites.header.tsv.sauv). Columns are found by name, so a smaller file
//! with the same names works too.
//!
//! Output, in --out-dir, laid out as AnnotSV reads Users/GRCh38/:
//!
//!   SVincludedInFt/<prefix>_DEL.formatted.sorted.bed   DEL and DEL:ME:*
//!   SVincludedInFt/<prefix>_DUP.formatted.sorted.bed   DUP
//!   SVincludedInFt/<prefix>_INV.formatted.sorted.bed   INV
//!   AnyOverlap/<prefix>_INS.formatted.sorted.bed       INS and INS:ME:*
//!
//! each with its .header.tsv. Run with -overlap 80 -reciprocal 1, AnnotSV
//! reports for a record the sites of a file that share at least 80% of both
//! lengths. An insertion covers one base in AnnotSV, so overlap cannot match
//! insertions: each gnomAD insertion is written as a window of
//! --insertion-distance bases on both sides of its position instead, and
//! AnnotSV reports every window the record touches. annotsv-collect then
//! applies the same-allele rule to the reported sites.
//!
//! AnnotSV removes repeated values column by column when several sites match,
//! which would break the line-up of separate columns. So each line carries
//! one annotation column holding every field of the site, joined by '|':
//!
//!   site|type|start|end|svlen|an|ac|af|homozygotes|grpmax_af|grpmax_group|
//!   grpmax_an|filter
//!
//! start and end are the site's own BED coordinates (not the window).
//! grpmax_group is the ancestry group whose frequency equals GRPMAX_AF, and
//! grpmax_an its allele number. BND, CPX, CTX and CNV sites (CNV:
//! multi-allelic copy-number sites without one allele frequency) are left out
//! and counted.
use crate::io::{create, open, Res};
use crate::text::{fields, float, int, item, write_items, Tally, EMPTY};
use clap::Args as ClapArgs;
use std::collections::HashMap;
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub bed: String,
    #[arg(long)]
    pub header: String,
    #[arg(long, default_value = "gnomAD_SV_v4_1")]
    pub prefix: String,
    #[arg(long, default_value_t = 500)]
    pub insertion_distance: i64,
    #[arg(long)]
    pub out_dir: String,
    #[arg(long)]
    pub counts: String,
}

const GROUPS: [&str; 10] = ["afr", "ami", "amr", "asj", "eas", "fin", "mid", "nfe", "rmi", "sas"];
const FIELDS: [&str; 9] = ["name", "svtype", "SVLEN", "AN", "AC", "AF", "N_HOMALT", "GRPMAX_AF", "FILTER"];
const MODE: [(&str, &str); 4] =
    [("DEL", "SVincludedInFt"), ("DUP", "SVincludedInFt"), ("INV", "SVincludedInFt"), ("INS", "AnyOverlap")];

fn group_of(svtype: &str) -> Option<&'static str> {
    match svtype.split(':').next() {
        Some("DEL") => Some("DEL"),
        Some("INS") => Some("INS"),
        _ if svtype == "DUP" => Some("DUP"),
        _ if svtype == "INV" => Some("INV"),
        _ => None,
    }
}

fn clean(value: &str) -> String {
    let v = value.trim().replace(['|', ';', '\t'], "_");
    if v.is_empty() { EMPTY.into() } else { v }
}

fn number(text: &str) -> f64 {
    float(text).unwrap_or(0.0)
}

/// Python's math.isclose with a relative tolerance of 1e-9.
fn same_number(a: &str, b: &str) -> bool {
    let (Some(x), Some(y)) = (float(a), float(b)) else { return false };
    x == y || ((x - y).abs() <= 1e-9 * x.abs().max(y.abs()) && x.is_finite() && y.is_finite())
}

pub fn run(a: Args) -> Res<()> {
    let mut first = String::new();
    open(&a.header)?.read_line(&mut first).map_err(|e| format!("{}: {}", a.header, e))?;
    let names: Vec<&str> = fields(first.trim_end_matches('\n').trim_start_matches('#'));
    let index: HashMap<&str, usize> = names.iter().enumerate().map(|(i, n)| (*n, i)).collect();
    let group_names: Vec<(String, String)> = GROUPS.iter().map(|g| (format!("AF_{}", g), format!("AN_{}", g))).collect();
    let missing: Vec<&str> = FIELDS.iter().copied().chain(group_names.iter().map(|g| g.0.as_str()))
        .chain(group_names.iter().map(|g| g.1.as_str())).filter(|n| !index.contains_key(n)).collect();
    if !missing.is_empty() {
        return Err(format!("{} lacks column(s): {}", a.header, missing.join(", ")));
    }
    let groups: Vec<(&str, usize, usize)> =
        GROUPS.iter().zip(&group_names).map(|(g, (af, an))| (*g, index[af.as_str()], index[an.as_str()])).collect();
    let mut counts = Tally::default();
    let mut lines: HashMap<&str, Vec<(String, i64, i64, String)>> = HashMap::new();
    for line in open(&a.bed)?.lines() {
        let line = line.map_err(|e| format!("{}: {}", a.bed, e))?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f = fields(&line);
        if f.len() != names.len() {
            return Err(format!("a line has {} columns, the header {}", f.len(), names.len()));
        }
        let get = |n: &str| f[index[n]];
        let Some(kind) = group_of(get("svtype")) else {
            counts.add(format!("left_out:{}", get("svtype")), 1);
            continue;
        };
        let position = |s: &str| int(s).ok_or(format!("{}: '{}' is not a position", a.bed, s));
        let (start, end) = (position(f[1])?, position(f[2])?);
        let top = get("GRPMAX_AF");
        let (mut group, mut group_an) = (EMPTY, EMPTY);
        for (g, af, an) in &groups {
            if same_number(f[*af], top) && (group == EMPTY || number(f[*an]) > number(group_an)) {
                (group, group_an) = (*g, f[*an]);
            }
        }
        counts.add(format!("grpmax_group:{}", if group != EMPTY { "found" } else { "not_found" }), 1);
        let packed = [get("name"), get("svtype"), &start.to_string(), &end.to_string(), get("SVLEN"), get("AN"),
            get("AC"), get("AF"), get("N_HOMALT"), top, group, group_an, get("FILTER")].map(clean).join("|");
        let (lo, hi) = if kind == "INS" {
            ((start - a.insertion_distance - 1).max(0), start + a.insertion_distance + 2)
        } else {
            (start, end)
        };
        let chrom = f[0].strip_prefix("chr").unwrap_or(f[0]).to_string();
        lines.entry(kind).or_default().push((chrom, lo, hi, packed));
        counts.add(format!("kept:{}", kind), 1);
        counts.add(format!("filter:{}:{}", kind, if get("FILTER") == "PASS" { "PASS" } else { "other" }), 1);
    }
    for (kind, mode) in MODE {
        let folder = format!("{}/{}", a.out_dir, mode);
        std::fs::create_dir_all(&folder).map_err(|e| format!("{}: {}", folder, e))?;
        let Some(rows) = lines.get_mut(kind) else {
            // AnnotSV warns on an empty user file and drops its header;
            // without a file the records of this type read not_assessed
            counts.add(format!("no_sites:{}", kind), 1);
            continue;
        };
        let stem = format!("{}/{}_{}", folder, a.prefix, kind);
        let mut w = create(&format!("{}.header.tsv", stem))?;
        writeln!(w, "#chrom\tstart\tend\t{}_{}_sites", a.prefix, kind).and_then(|_| w.flush()).map_err(|e| e.to_string())?;
        // AnnotSV sorts its own files with LC_ALL=C sort -k1,1 -k2,2n
        rows.sort_by(|x, y| (&x.0, x.1, x.2).cmp(&(&y.0, y.1, y.2)));
        let mut w = create(&format!("{}.formatted.sorted.bed", stem))?;
        for (chrom, lo, hi, packed) in rows.iter() {
            writeln!(w, "{}\t{}\t{}\t{}", chrom, lo, hi, packed).map_err(|e| e.to_string())?;
        }
        w.flush().map_err(|e| e.to_string())?;
    }
    let mut items = vec![item("insertion_window_each_side", a.insertion_distance)];
    items.extend(counts.rows());
    write_items(&a.counts, &items)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn types_and_numbers() {
        assert_eq!(group_of("DEL:ME:ALU"), Some("DEL"));
        assert_eq!(group_of("INS"), Some("INS"));
        assert_eq!(group_of("DUP"), Some("DUP"));
        assert_eq!(group_of("DUP:TANDEM"), None);
        assert_eq!(group_of("BND"), None);
        assert!(same_number("0.1", "1e-1"));
        assert!(!same_number("0.1", "0.1001"));
        assert!(!same_number("NA", "NA"));
        assert_eq!(clean(" a|b;c "), "a_b_c");
        assert_eq!(clean(""), ".");
    }
}
