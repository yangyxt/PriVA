//! The ClinVar records that PriVA's VEP-annotated ClinVar lacks (they are
//! missing from ClinVar's VCF: over 10,000 bases, or copy-number records
//! with inner and outer coordinates), written as a sites-only VCF with
//! symbolic alleles so that nmd_projector can judge their effect.
//!
//! Types and alleles: Deletion and copy number loss -> <DEL>; Duplication
//! (HGVS dup, a copy right after the original) -> <DUP:TANDEM>; copy
//! number gain -> <DUP> (where the extra copy lies is unknown, so
//! nmd_projector leaves it not assessed); Inversion -> <INV>. Copy-number
//! records are flagged IMPRECISE. REF is the reference base before the
//! event, read from the FASTA through its .fai index.

use crate::table::{int, open_in, open_out, write_counts, Header};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, Read, Seek, SeekFrom, Write};

struct Fai {
    order: Vec<String>,
    /// name -> (length, offset, line bases, line width)
    index: HashMap<String, (i64, u64, u64, u64)>,
}

fn read_fai(fasta: &str) -> Result<Fai, String> {
    let path = format!("{fasta}.fai");
    let mut order = Vec::new();
    let mut index = HashMap::new();
    for line in open_in(&path).map_err(|e| e.to_string())?.lines() {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 {
            return Err(format!("{path}: short line"));
        }
        let n = |i: usize| f[i].parse::<u64>().map_err(|_| format!("{path}: bad number"));
        index.insert(f[0].to_string(), (n(1)? as i64, n(2)?, n(3)?, n(4)?));
        order.push(f[0].to_string());
    }
    Ok(Fai { order, index })
}

fn base_at(file: &mut File, fai: &Fai, chrom: &str, pos: i64) -> Result<char, String> {
    let (len, off, lb, lw) = fai.index[chrom];
    if pos < 1 || pos > len {
        return Err(format!("{chrom}:{pos} outside the sequence"));
    }
    let p = (pos - 1) as u64;
    file.seek(SeekFrom::Start(off + p / lb * lw + p % lb)).map_err(|e| e.to_string())?;
    let mut b = [0u8; 1];
    file.read_exact(&mut b).map_err(|e| e.to_string())?;
    Ok((b[0] as char).to_ascii_uppercase())
}

pub struct Args<'a> {
    pub summary: &'a str,
    pub exclude_vcf: &'a str,
    pub fasta: &'a str,
    pub min_size: i64,
    pub out: &'a str,
    pub counts: &'a str,
}

pub fn build(a: &Args) -> Result<(), String> {
    let mut exclude: HashSet<String> = HashSet::new();
    for line in open_in(a.exclude_vcf).map_err(|e| e.to_string())?.lines() {
        let line = line.map_err(|e| e.to_string())?;
        if !line.starts_with('#') {
            if let Some(id) = line.split('\t').nth(2) {
                exclude.insert(id.to_string());
            }
        }
    }
    let fai = read_fai(a.fasta)?;
    let mut fasta = File::open(a.fasta).map_err(|e| format!("{}: {e}", a.fasta))?;
    let needed = ["Type", "Assembly", "Chromosome", "Start", "Stop", "VariationID"];
    let mut lines = open_in(a.summary).map_err(|e| e.to_string())?.lines();
    let head = lines.next().ok_or("empty summary table")?.map_err(|e| e.to_string())?;
    let h = Header::parse(&head, a.summary, &needed)?;
    let mut seen: HashSet<String> = HashSet::new();
    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    // (contig rank, POS, line)
    let mut rows: Vec<(usize, i64, String)> = Vec::new();
    let rank: HashMap<&str, usize> = fai.order.iter().enumerate().map(|(i, c)| (c.as_str(), i)).collect();
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        let f: Vec<&str> = line.split('\t').collect();
        if h.get(&f, "Assembly") != "GRCh38" {
            continue;
        }
        let ty = h.get(&f, "Type");
        let (alt, svtype) = match ty {
            "Deletion" | "copy number loss" => ("<DEL>", "DEL"),
            "Duplication" => ("<DUP:TANDEM>", "DUP"),
            "copy number gain" => ("<DUP>", "DUP"),
            "Inversion" => ("<INV>", "INV"),
            _ => continue,
        };
        let id = h.get(&f, "VariationID");
        if !seen.insert(id.to_string()) {
            continue;
        }
        if exclude.contains(id) {
            *counts.entry(format!("in_clinvar_vcf:{ty}")).or_default() += 1;
            continue;
        }
        let (Some(s), Some(e)) = (int(h.get(&f, "Start")), int(h.get(&f, "Stop"))) else {
            *counts.entry(format!("no_coordinates:{ty}")).or_default() += 1;
            continue;
        };
        if s <= 1 || e <= s {
            *counts.entry(format!("no_coordinates:{ty}")).or_default() += 1;
            continue;
        }
        let n = e - s + 1;
        if !ty.starts_with("copy number") && n < a.min_size {
            *counts.entry(format!("under_min_size:{ty}")).or_default() += 1;
            continue;
        }
        let c = h.get(&f, "Chromosome");
        let chrom = if c == "MT" || c == "M" { "chrM".to_string() } else { format!("chr{c}") };
        let Some(&r) = rank.get(chrom.as_str()) else {
            *counts.entry(format!("contig_not_in_fasta:{ty}")).or_default() += 1;
            continue;
        };
        if e > fai.index[&chrom].0 {
            *counts.entry(format!("past_contig_end:{ty}")).or_default() += 1;
            continue;
        }
        let refb = base_at(&mut fasta, &fai, &chrom, s - 1)?;
        let mut info = format!(
            "SVTYPE={svtype};END={e};SVLEN={};CLINVAR_TYPE={}",
            if svtype == "DEL" { -n } else { n },
            ty.replace(' ', "_")
        );
        if ty.starts_with("copy number") {
            info.push_str(";IMPRECISE");
        }
        rows.push((r, s - 1, format!("{chrom}\t{}\t{id}\t{refb}\t{alt}\t.\tPASS\t{info}", s - 1)));
        *counts.entry(format!("written:{ty}")).or_default() += 1;
    }
    rows.sort_by(|x, y| (x.0, x.1, &x.2).cmp(&(y.0, y.1, &y.2)));
    let used: HashSet<usize> = rows.iter().map(|r| r.0).collect();
    let mut out = open_out(a.out).map_err(|e| e.to_string())?;
    let w = |out: &mut Box<dyn Write>, s: &str| writeln!(out, "{s}").map_err(|e| e.to_string());
    w(&mut out, "##fileformat=VCFv4.2")?;
    w(&mut out, "##source=history_matcher large-records-vcf: ClinVar summary-table records of types Deletion, Duplication, Inversion (min size), copy number loss and gain that the ClinVar VCF lacks")?;
    for (i, c) in fai.order.iter().enumerate() {
        if used.contains(&i) {
            w(&mut out, &format!("##contig=<ID={c},length={}>", fai.index[c].0))?;
        }
    }
    for line in [
        "##ALT=<ID=DEL,Description=\"Deletion (ClinVar Deletion or copy number loss)\">",
        "##ALT=<ID=DUP:TANDEM,Description=\"Tandem duplication (ClinVar Duplication, HGVS dup)\">",
        "##ALT=<ID=DUP,Description=\"Copy number gain; position of the extra copy unknown\">",
        "##ALT=<ID=INV,Description=\"Inversion\">",
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Last base of the event (ClinVar Stop)\">",
        "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length of the event\">",
        "##INFO=<ID=CLINVAR_TYPE,Number=1,Type=String,Description=\"ClinVar variant type\">",
        "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Copy-number record; ends not exact\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ] {
        w(&mut out, line)?;
    }
    for (_, _, line) in &rows {
        w(&mut out, line)?;
    }
    out.flush().map_err(|e| e.to_string())?;
    let items: Vec<(String, String)> = counts.into_iter().map(|(k, v)| (k, v.to_string())).collect();
    write_counts(a.counts, &items).map_err(|e| e.to_string())
}
