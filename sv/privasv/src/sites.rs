//! Sites-only VCFs of the kept records: for STIX (DEL, DUP, INV, INS;
//! breakends are left out and counted) and for AnnotSV (the same types,
//! with one placeholder sample, since AnnotSV refuses a VCF without
//! FORMAT; AnnotSV skips records under its minimum size). No genotypes are written; IDs are kept so results
//! join back.
use crate::io::{create, read_ids, write_counts, Res};
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub vcf: String,
    #[arg(long)]
    pub keep_ids: Option<String>,
    /// stix or annotsv
    #[arg(long = "for")]
    pub target: String,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

pub fn run(a: Args) -> Res<()> {
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    let annotsv = a.target == "annotsv";
    if !annotsv && a.target != "stix" {
        return Err("--for must be stix or annotsv".into());
    }
    let mut vcf = Vcf::open(&a.vcf)?;
    let mut w = create(&a.out)?;
    let emit = |w: &mut std::io::BufWriter<std::fs::File>, s: &str| writeln!(w, "{}", s).map_err(|e| e.to_string());
    emit(&mut w, "##fileformat=VCFv4.2")?;
    for h in &vcf.header {
        if h.starts_with("##contig=") {
            emit(&mut w, h)?;
        }
    }
    for h in [
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">",
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">",
        "##INFO=<ID=CIPOS,Number=2,Type=Integer,Description=\"Confidence interval around POS\">",
        "##INFO=<ID=CIEND,Number=2,Type=Integer,Description=\"Confidence interval around END\">",
        "##ALT=<ID=DEL,Description=\"Deletion\">", "##ALT=<ID=DUP,Description=\"Duplication\">",
        "##ALT=<ID=INV,Description=\"Inversion\">", "##ALT=<ID=INS,Description=\"Insertion\">",
    ] {
        emit(&mut w, h)?;
    }
    if annotsv {
        emit(&mut w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Placeholder genotype\">")?;
        emit(&mut w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPLACEHOLDER")?;
    } else {
        emit(&mut w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
    }
    let mut tally: HashMap<String, u64> = HashMap::new();
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        let id = r.id();
        if keep.as_ref().map_or(false, |k| !k.contains(&id)) {
            continue;
        }
        let t = r.sv_type();
        let t = match t.as_str() { "LOSS" => "DEL".to_string(), "GAIN" => "DUP".to_string(), _ => t };
        let ok = matches!(t.as_str(), "DEL" | "DUP" | "INV" | "INS");
        if !ok {
            *tally.entry(format!("left_out:{}", t)).or_default() += 1;
            continue;
        }
        *tally.entry(format!("written:{}", t)).or_default() += 1;
        let pos = r.pos();
        let end = if t == "INS" { pos + 1 } else { r.end().max(pos + 1) };
        let len = if t == "INS" {
            r.info_u64("SVLEN").unwrap_or_else(|| {
                let alt = r.alt().split(',').next().unwrap_or("");
                (alt.len() as u64).saturating_sub(r.reference().len() as u64)
            })
        } else {
            end - pos
        };
        let mut info = format!("SVTYPE={};END={};SVLEN={}", t, end, if t == "DEL" { format!("-{}", len) } else { len.to_string() });
        for k in ["CIPOS", "CIEND"] {
            if let Some(v) = r.info(k) {
                info.push_str(&format!(";{}={}", k, v));
            }
        }
        let base = r.reference().chars().next().unwrap_or('N');
        let mut rec = format!("{}\t{}\t{}\t{}\t<{}>\t.\tPASS\t{}", r.chrom(), pos, id, base, t, info);
        if annotsv {
            rec.push_str("\tGT\t0/1");
        }
        emit(&mut w, &rec)?;
    }
    w.flush().map_err(|e| e.to_string())?;
    let mut v: Vec<_> = tally.into_iter().map(|(k, n)| (k, n.to_string())).collect();
    v.sort();
    write_counts(&a.counts, &v)
}
