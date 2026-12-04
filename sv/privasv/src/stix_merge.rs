//! Joins the STIX VCFs of the parts of one sample set into one STIX VCF.
//!
//! A large index is built in parts (about 50 to 100 samples each): the same
//! sites are queried in every part, and each part counts its own samples.
//! Per record the counts add up: STIX_ZERO and STIX_ONE are summed and
//! STIX_SAMPLE_DEPTH (sample|reads of the samples with reads) is put end to
//! end. STIX_QUANTS and STIX_QUANT_DEPTHS cannot be joined and are left out.
//! A record is written only when every part assessed it; the others are
//! counted and left out, as STIX leaves out a site it could not query (the
//! frequency step reads both as not assessed).
use crate::io::{create, put_str, write_counts, Res};
use crate::text::EMPTY;
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::HashMap;
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// STIX VCFs of the parts (one per part)
    #[arg(long, num_args = 1.., required = true)]
    pub parts: Vec<String>,
    /// Stop unless this many parts are given
    #[arg(long)]
    pub expected_parts: Option<usize>,
    /// STIX VCF of the joined counts to write
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: Option<String>,
}

/// One part's counts of one record.
struct Found {
    zero: u64,
    one: u64,
    min_reads: u64,
    depth: String,
}

fn found(r: &Rec) -> Res<Option<Found>> {
    let (zero, one) = match (r.info_u64("STIX_ZERO"), r.info_u64("STIX_ONE")) {
        (Some(z), Some(o)) => (z, o),
        _ => return Ok(None),
    };
    Ok(Some(Found {
        zero,
        one,
        min_reads: r.info_u64("STIX_ONE_MIN_READS").unwrap_or(1),
        depth: match r.info("STIX_SAMPLE_DEPTH") {
            Some(d) if d != "." => d.to_string(),
            _ => String::new(),
        },
    }))
}

/// The record's INFO without STIX's own fields.
fn own_info(info: &str) -> String {
    info.split(';').filter(|x| !x.starts_with("STIX_") && *x != EMPTY).collect::<Vec<_>>().join(";")
}

pub fn run(a: Args) -> Res<()> {
    if let Some(n) = a.expected_parts {
        if n != a.parts.len() {
            return Err(format!("{} parts given, {} expected", a.parts.len(), n));
        }
    }
    let mut by_id: Vec<HashMap<String, Found>> = Vec::new();
    let mut header: Vec<String> = Vec::new();
    let mut rows: Vec<Vec<String>> = Vec::new();
    let mut first_ids: HashMap<String, usize> = HashMap::new();
    for (p, path) in a.parts.iter().enumerate() {
        let mut v = Vcf::open(path)?;
        if p == 0 {
            header = v.header.iter().filter(|h| !h.starts_with("##INFO=<ID=STIX_QUANT")).cloned().collect();
        }
        let mut part = HashMap::new();
        while let Some(line) = v.next_line()? {
            let r = Rec::parse(&line)?;
            let id = r.id();
            if let Some(f) = found(&r)? {
                if part.insert(id.clone(), f).is_some() {
                    return Err(format!("{}: record {} twice", path, id));
                }
            }
            if !first_ids.contains_key(&id) {
                first_ids.insert(id, rows.len());
                rows.push(r.f.iter().take(8).map(|x| x.to_string()).collect());
            }
        }
        by_id.push(part);
    }
    let mut w = create(&a.out)?;
    for h in &header {
        writeln!(w, "{}", h).map_err(|e| e.to_string())?;
    }
    let (mut written, mut partial, mut samples) = (0u64, 0u64, 0u64);
    for row in &rows {
        let parts: Vec<&Found> = by_id.iter().filter_map(|m| m.get(&row[2])).collect();
        if parts.len() != by_id.len() {
            partial += 1;
            continue;
        }
        let (zero, one): (u64, u64) = (parts.iter().map(|f| f.zero).sum(), parts.iter().map(|f| f.one).sum());
        if parts.iter().any(|f| f.min_reads != parts[0].min_reads) {
            return Err(format!("{}: the parts use different read limits for STIX_ONE", row[2]));
        }
        samples = samples.max(zero + one);
        let mut own = own_info(&row[7]);
        if !own.is_empty() {
            own.push(';');
        }
        own.push_str(&format!("STIX_ZERO={};STIX_ONE={}", zero, one));
        if parts[0].min_reads != 1 {
            own.push_str(&format!(";STIX_ONE_MIN_READS={}", parts[0].min_reads));
        }
        let depth: Vec<&str> = parts.iter().map(|f| f.depth.as_str()).filter(|d| !d.is_empty()).collect();
        if !depth.is_empty() {
            own.push_str(&format!(";STIX_SAMPLE_DEPTH={}", depth.join(",")));
        }
        let out: Vec<&str> = row[..7].iter().map(String::as_str).chain([own.as_str()]).collect();
        put_str(&mut w, &out)?;
        written += 1;
    }
    w.flush().map_err(|e| e.to_string())?;
    if let Some(path) = &a.counts {
        let mut c: Vec<(String, String)> = vec![
            ("parts".into(), a.parts.len().to_string()),
            ("records_seen".into(), rows.len().to_string()),
            ("records_written".into(), written.to_string()),
            ("records_not_assessed_by_every_part".into(), partial.to_string()),
            ("samples_in_all_parts".into(), samples.to_string()),
        ];
        c.sort();
        write_counts(path, &c)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    const HEAD: &str = "##fileformat=VCFv4.2\n##INFO=<ID=STIX_ZERO,Number=1,Type=Integer,Description=\"x\">\n\
        ##INFO=<ID=STIX_QUANTS,Number=3,Type=Integer,Description=\"x\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    fn part(dir: &std::path::Path, name: &str, body: &str) -> String {
        let p = dir.join(name);
        fs::write(&p, format!("{}{}", HEAD, body)).unwrap();
        p.display().to_string()
    }

    fn line(id: &str, info: &str) -> String {
        format!("chr1\t100\t{}\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=900{}\n", id, info)
    }

    #[test]
    fn counts_add_up_and_a_record_a_part_skipped_is_left_out() {
        let dir = std::env::temp_dir().join(format!("stix_merge_test_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let a = part(&dir, "a.vcf", &(line("SV1", ";STIX_ZERO=48;STIX_ONE=2;STIX_QUANTS=1,2,3;STIX_SAMPLE_DEPTH=A|3,B|1")
            + &line("SV2", ";STIX_ZERO=50;STIX_ONE=0") + &line("SV3", ";STIX_ZERO=50;STIX_ONE=0")));
        let b = part(&dir, "b.vcf", &(line("SV1", ";STIX_ZERO=8;STIX_ONE=1;STIX_SAMPLE_DEPTH=C|7")
            + &line("SV2", ";STIX_ZERO=9;STIX_ONE=0")));
        let out = dir.join("out.vcf").display().to_string();
        let counts = dir.join("counts.tsv").display().to_string();
        run(Args { parts: vec![a.clone(), b.clone()], expected_parts: Some(2), out: out.clone(), counts: Some(counts.clone()) }).unwrap();
        let text = fs::read_to_string(&out).unwrap();
        let recs: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(recs.len(), 2);
        assert!(recs[0].ends_with("SVTYPE=DEL;END=900;STIX_ZERO=56;STIX_ONE=3;STIX_SAMPLE_DEPTH=A|3,B|1,C|7"), "{}", recs[0]);
        assert!(recs[1].ends_with("SVTYPE=DEL;END=900;STIX_ZERO=59;STIX_ONE=0"));
        assert!(!text.contains("STIX_QUANT"));
        let c = fs::read_to_string(&counts).unwrap();
        assert!(c.contains("records_not_assessed_by_every_part\t1"), "{}", c);
        assert!(c.contains("samples_in_all_parts\t59"), "{}", c);
        assert!(run(Args { parts: vec![a], expected_parts: Some(2), out: out.clone(), counts: None }).is_err());
        assert!(run(Args { parts: vec![b.clone(), b], expected_parts: None, out: out.clone(), counts: None }).is_ok());
        // parts of a file without sites: a header and nothing else
        let (e, f) = (part(&dir, "e.vcf", ""), part(&dir, "f.vcf", ""));
        run(Args { parts: vec![e, f], expected_parts: Some(2), out: out.clone(), counts: Some(counts.clone()) }).unwrap();
        assert!(fs::read_to_string(&out).unwrap().lines().all(|l| l.starts_with('#')));
        assert!(fs::read_to_string(&counts).unwrap().contains("records_written\t0"));
        // parts that use different read limits for STIX_ONE cannot be joined
        let g = part(&dir, "g.vcf", &line("SV1", ";STIX_ZERO=8;STIX_ONE=1;STIX_ONE_MIN_READS=3;STIX_SAMPLE_DEPTH=C|7"));
        let h = part(&dir, "h.vcf", &line("SV1", ";STIX_ZERO=8;STIX_ONE=1;STIX_ONE_MIN_READS=1;STIX_SAMPLE_DEPTH=D|7"));
        assert!(run(Args { parts: vec![g, h], expected_parts: Some(2), out, counts: None }).is_err());
        fs::remove_dir_all(&dir).unwrap();
    }
}
