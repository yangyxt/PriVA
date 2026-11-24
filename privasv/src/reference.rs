//! Reference genotypes for people a merged cohort SV file leaves missing
//! (user, 23 November 2026: "I hope we can check the depth of SV event's
//! breakpoints, if >= 10, then we can manually update ./. to 0/0 for the
//! cohort level per sample GTs").
//!
//! Why: each person's SV file reports only the records called in that
//! person, and merging people does no joint genotyping, so in the cohort
//! file a person without the record has a missing genotype ('./.' or '.'),
//! not 0/0. PriVA's pedigree rules read missing as unknown: no de novo
//! call, no affected non-carrier.
//!
//! Three commands:
//!   keep-records      the records of a VCF whose ID is listed, with their
//!                     genotypes, as a smaller VCF for the two below
//!   breakpoint-depth  one person's gVCF read once: for each breakpoint of
//!                     the given records, the depth of the gVCF record
//!                     that covers it (MIN_DP of a reference block, else
//!                     DP), its GQ, FILTER and kind
//!   reference-fill    writes the records again with a missing genotype
//!                     turned into 0/0 (or 0 where the cell is haploid)
//!                     when the rule below holds
//!
//! A record's breakpoints are the base before it (POS) and the base after
//! it (END + 1); an insertion or a breakend has POS and POS + 1. Both lie
//! outside the changed bases, so a person who carries the record on one
//! copy or on both is still covered there.
//!
//! The rule for one missing cell (a person and a record):
//!   1 the person has a depth table, and at every breakpoint of the record
//!     the depth is at least --min-depth (10); and, when asked, the GQ is
//!     at least --min-gq (0: not asked), the gVCF record passed its
//!     FILTER (--need-pass, off) and the place lies in a reference block,
//!     not on a variant record of the small-variant caller (--block-only,
//!     off);
//!   2 the person does not carry a similar record nearby: another record
//!     of the cohort file, of the same type, in which the person has a
//!     non-reference genotype (whatever its filter), whose two ends lie
//!     within --window bases (500) of this record's ends or which shares
//!     at least half of the longer of the two spans. Such a person has
//!     the event in another record that the merge did not join; calling
//!     them reference here would make an inherited event look new.
//! Depth shows that the place was sequenced well enough for the caller to
//! have reported the record; it is not a genotype call, so a call the SV
//! caller missed becomes a wrong 0/0. Carrier genotypes, 0/0 calls of the
//! caller and partly missing genotypes are never changed.
use crate::io::{create, create_gz, finish_gz, open, put_str, read_ids, write_counts, Res, Tsv};
use crate::text::Tally;
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct KeepArgs {
    #[arg(long)]
    pub vcf: String,
    /// Record IDs to keep, one per line
    #[arg(long)]
    pub keep_ids: String,
    /// The smaller VCF (.gz for gzip)
    #[arg(long)]
    pub out: String,
}

/// The listed records of a VCF, header and genotypes unchanged.
pub fn keep(a: KeepArgs) -> Res<()> {
    let wanted = read_ids(&a.keep_ids)?;
    let mut vcf = Vcf::open(&a.vcf)?;
    let gz = a.out.ends_with(".gz");
    let mut plain = if gz { None } else { Some(create(&a.out)?) };
    let mut packed = if gz { Some(create_gz(&a.out)?) } else { None };
    let mut emit = |s: &str| -> Res<()> {
        match (&mut plain, &mut packed) {
            (Some(w), _) => writeln!(w, "{}", s),
            (_, Some(w)) => writeln!(w, "{}", s),
            _ => Ok(()),
        }
        .map_err(|e| e.to_string())
    };
    for h in &vcf.header {
        emit(h)?;
    }
    while let Some(line) = vcf.next_line()? {
        let head: String = line.splitn(9, '\t').take(8).collect::<Vec<_>>().join("\t");
        if wanted.contains(&Rec::parse(&head)?.id()) {
            emit(&line)?;
        }
    }
    drop(emit);
    if let Some(mut w) = plain {
        w.flush().map_err(|e| e.to_string())?;
    }
    if let Some(w) = packed {
        finish_gz(w)?;
    }
    Ok(())
}

#[derive(ClapArgs)]
pub struct DepthArgs {
    /// VCF with the records to look up (genotypes are not read)
    #[arg(long)]
    pub vcf: String,
    /// Only records whose ID is listed
    #[arg(long)]
    pub keep_ids: Option<String>,
    /// The person's gVCF (reference blocks with MIN_DP, variant records with DP)
    #[arg(long)]
    pub gvcf: String,
    /// The person's name, as in the cohort VCF's sample columns
    #[arg(long)]
    pub person: String,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: Option<String>,
}

#[derive(ClapArgs)]
pub struct FillArgs {
    /// VCF with the records to fill (with genotypes)
    #[arg(long)]
    pub vcf: String,
    /// The whole cohort VCF, for the similar-record rule; without it only
    /// the records of --vcf are compared with each other
    #[arg(long)]
    pub cohort_vcf: Option<String>,
    /// Depth tables of breakpoint-depth, one per person
    #[arg(long, num_args = 1.., required = true)]
    pub depth: Vec<String>,
    #[arg(long, default_value_t = 10)]
    pub min_depth: u64,
    /// Least GQ of the covering gVCF record (0: not asked)
    #[arg(long, default_value_t = 0)]
    pub min_gq: u64,
    /// The covering gVCF record must have passed its FILTER
    #[arg(long)]
    pub need_pass: bool,
    /// Both breakpoints must lie in a reference block of the gVCF: a place
    /// where the small-variant caller wrote a variant record is not filled
    #[arg(long)]
    pub block_only: bool,
    /// Ends of a similar record lie within this many bases
    #[arg(long, default_value_t = 500)]
    pub window: u64,
    /// The filled VCF (.gz for gzip)
    #[arg(long)]
    pub out: String,
    /// One row per record: missing people and what became of them
    #[arg(long)]
    pub out_table: String,
    #[arg(long)]
    pub counts: String,
}

/// The two bases outside a record where its reads must be seen.
pub fn breakpoints(r: &Rec) -> [u64; 2] {
    let pos = r.pos();
    let end = r.end();
    if end > pos && r.sv_type() != "INS" && r.sv_type() != "BND" { [pos, end + 1] } else { [pos, pos + 1] }
}

/// The record's span for the similar-record rule: start, end (start for
/// records without a span) and a type word.
fn span(r: &Rec) -> (u64, u64, String) {
    let t = r.sv_type();
    let pos = r.pos();
    let end = if t == "INS" || t == "BND" { pos } else { r.end().max(pos) };
    (pos, end, t)
}

fn value<'a>(format: &str, cell: &'a str, key: &str) -> Option<&'a str> {
    let i = format.split(':').position(|k| k == key)?;
    cell.split(':').nth(i).filter(|v| !v.is_empty() && *v != ".")
}

pub fn depth(a: DepthArgs) -> Res<()> {
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    // wanted places per chromosome, sorted
    let mut wanted: HashMap<String, Vec<u64>> = HashMap::new();
    let mut vcf = Vcf::open(&a.vcf)?;
    let mut records = 0u64;
    while let Some(line) = vcf.next_line()? {
        // only the first eight columns are needed
        let head: String = line.splitn(9, '\t').take(8).collect::<Vec<_>>().join("\t");
        let r = Rec::parse(&head)?;
        if keep.as_ref().map_or(false, |k| !k.contains(&r.id())) {
            continue;
        }
        records += 1;
        wanted.entry(r.chrom().to_string()).or_default().extend(breakpoints(&r));
    }
    for v in wanted.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
    let places: u64 = wanted.values().map(|v| v.len() as u64).sum();
    // place -> depth, GQ, FILTER, kind; the lowest depth when two gVCF
    // records cover a place
    let mut found: HashMap<(String, u64), (u64, String, String, &'static str)> = HashMap::new();
    let mut input = open(&a.gvcf)?;
    let mut line = String::new();
    let (mut gvcf_records, mut samples) = (0u64, 0usize);
    loop {
        line.clear();
        if input.read_line(&mut line).map_err(|e| format!("{}: {}", a.gvcf, e))? == 0 {
            break;
        }
        if line.starts_with('#') {
            if line.starts_with("#CHROM") {
                samples = line.trim_end().split('\t').count().saturating_sub(9);
                if samples != 1 {
                    return Err(format!("{} has {} sample columns; a gVCF of one person is expected", a.gvcf, samples));
                }
            }
            continue;
        }
        gvcf_records += 1;
        let f: Vec<&str> = line.trim_end_matches(&['\n', '\r'][..]).split('\t').collect();
        if f.len() < 10 {
            continue;
        }
        let Some(list) = wanted.get(f[0]) else { continue };
        let Ok(start) = f[1].parse::<u64>() else { continue };
        let block = f[4] == "<NON_REF>";
        let end = f[7].split(';').find_map(|x| x.strip_prefix("END=")).and_then(|x| x.parse::<u64>().ok())
            .unwrap_or(start + (f[3].len() as u64).saturating_sub(1)).max(start);
        let from = list.partition_point(|p| *p < start);
        if from >= list.len() || list[from] > end {
            continue;
        }
        let d = value(f[8], f[9], "MIN_DP").or_else(|| value(f[8], f[9], "DP")).and_then(|v| v.parse::<u64>().ok());
        let gq = value(f[8], f[9], "GQ").unwrap_or(".").to_string();
        let kind = if block { "reference_block" } else { "variant_record" };
        for p in list[from..].iter().take_while(|p| **p <= end) {
            let Some(d) = d else {
                found.entry((f[0].to_string(), *p)).or_insert((0, gq.clone(), f[6].to_string(), "no_depth_value"));
                continue;
            };
            let e = found.entry((f[0].to_string(), *p)).or_insert((d, gq.clone(), f[6].to_string(), kind));
            if d < e.0 {
                *e = (d, gq.clone(), f[6].to_string(), kind);
            }
        }
    }
    if samples == 0 {
        return Err(format!("{} has no #CHROM line", a.gvcf));
    }
    let mut out = create_gz(&a.out)?;
    writeln!(out, "person\tchrom\tpos\tdepth\tgq\tfilter\tkind").map_err(|e| e.to_string())?;
    let mut counts = Tally::default();
    let mut chroms: Vec<&String> = wanted.keys().collect();
    chroms.sort();
    for c in chroms {
        for p in &wanted[c] {
            match found.get(&(c.clone(), *p)) {
                Some((d, gq, filter, kind)) => {
                    counts.add(format!("places:{}", kind), 1);
                    counts.add(if *d >= 10 { "places_with_depth_10_or_more" } else { "places_with_depth_under_10" }, 1);
                    writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}\t{}", a.person, c, p, d, gq, filter, kind)
                }
                None => {
                    counts.add("places:no_gvcf_record", 1);
                    writeln!(out, "{}\t{}\t{}\t.\t.\t.\tno_gvcf_record", a.person, c, p)
                }
            }
            .map_err(|e| e.to_string())?;
        }
    }
    finish_gz(out)?;
    if let Some(p) = &a.counts {
        let mut rows = vec![("records".to_string(), records.to_string()), ("places".to_string(), places.to_string()),
            ("gvcf_records_read".to_string(), gvcf_records.to_string())];
        rows.extend(counts.rows());
        write_counts(p, &rows)?;
    }
    Ok(())
}

/// One record of the cohort file with the people that carry it.
struct Carried {
    start: u64,
    end: u64,
    kind: String,
    id: String,
    people: Vec<u64>,
}

fn bit(people: &[u64], i: usize) -> bool {
    people[i / 64] >> (i % 64) & 1 == 1
}

fn carries(cell: &str, gt_index: usize) -> bool {
    cell.split(':').nth(gt_index).is_some_and(|g| g.split(|c| c == '/' || c == '|')
        .any(|x| x.parse::<u32>().is_ok_and(|n| n >= 1)))
}

/// Missing in every allele: './.', '.', '.|.'.
fn missing(gt: &str) -> bool {
    !gt.is_empty() && gt.split(|c| c == '/' || c == '|').all(|x| x == ".")
}

/// The carriers of every record of a VCF, per chromosome, sorted by start.
fn carriers(path: &str, names: &[String]) -> Res<HashMap<String, Vec<Carried>>> {
    let mut vcf = Vcf::open(path)?;
    let column: Vec<Option<usize>> = names.iter().map(|n| vcf.samples.iter().position(|s| s == n)).collect();
    if column.iter().any(|c| c.is_none()) {
        return Err(format!("{} lacks a person of the VCF to fill", path));
    }
    let words = names.len().div_ceil(64);
    let mut by: HashMap<String, Vec<Carried>> = HashMap::new();
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        let Some(gi) = r.format_index("GT") else { continue };
        let mut people = vec![0u64; words];
        let mut any = false;
        for (i, c) in column.iter().enumerate() {
            if r.f.get(9 + c.unwrap_or(0)).is_some_and(|cell| carries(cell, gi)) {
                people[i / 64] |= 1 << (i % 64);
                any = true;
            }
        }
        if any {
            let (start, end, kind) = span(&r);
            by.entry(r.chrom().to_string()).or_default().push(Carried { start, end, kind, id: r.id(), people });
        }
    }
    for v in by.values_mut() {
        v.sort_by_key(|c| c.start);
    }
    Ok(by)
}

/// Whether two records of one type are the same event for the rule: ends
/// within the window, or sharing at least half of the longer span.
fn similar(a: (u64, u64), b: (u64, u64), window: u64) -> bool {
    if a.0.abs_diff(b.0) <= window && a.1.abs_diff(b.1) <= window {
        return true;
    }
    let shared = (a.1.min(b.1) + 1).saturating_sub(a.0.max(b.0));
    let longer = (a.1 - a.0 + 1).max(b.1 - b.0 + 1);
    longer > 1 && shared * 2 >= longer
}

pub fn fill(a: FillArgs) -> Res<()> {
    let mut vcf = Vcf::open(&a.vcf)?;
    let names = vcf.samples.clone();
    // person -> (chromosome, place) -> passes the depth rule
    let mut seen: HashMap<String, HashMap<(String, u64), bool>> = HashMap::new();
    for path in &a.depth {
        let mut t = Tsv::open(path)?;
        let c: Vec<usize> = ["person", "chrom", "pos", "depth", "gq", "filter"].iter().map(|n| t.col(n))
            .collect::<Res<Vec<_>>>()?;
        let kind = if a.block_only { Some(t.col("kind")?) } else { None };
        while let Some(row) = t.row()? {
            let depth = row[c[3]].parse::<u64>().ok();
            let gq_ok = a.min_gq == 0 || row[c[4]].parse::<u64>().is_ok_and(|g| g >= a.min_gq);
            let pass_ok = !a.need_pass || matches!(row[c[5]].as_str(), "PASS" | ".");
            let block_ok = kind.is_none_or(|k| row[k] == "reference_block");
            let ok = depth.is_some_and(|d| d >= a.min_depth) && gq_ok && pass_ok && block_ok;
            seen.entry(row[c[0]].clone()).or_default()
                .insert((row[c[1]].clone(), row[c[2]].parse().unwrap_or(0)), ok);
        }
    }
    let tables: Vec<Option<&HashMap<(String, u64), bool>>> = names.iter().map(|n| seen.get(n)).collect();
    let near = carriers(a.cohort_vcf.as_deref().unwrap_or(&a.vcf), &names)?;
    let gz = a.out.ends_with(".gz");
    let mut plain = if gz { None } else { Some(create(&a.out)?) };
    let mut packed = if gz { Some(create_gz(&a.out)?) } else { None };
    let mut emit = |s: &str| -> Res<()> {
        match (&mut plain, &mut packed) {
            (Some(w), _) => writeln!(w, "{}", s),
            (_, Some(w)) => writeln!(w, "{}", s),
            _ => Ok(()),
        }
        .map_err(|e| e.to_string())
    };
    for h in &vcf.header {
        if h.starts_with("#CHROM") {
            emit("##INFO=<ID=TP_REF_FILLED,Number=1,Type=Integer,Description=\"People whose missing genotype was set \
                to reference because their gVCF shows enough depth at the record's breakpoints\">")?;
        }
        emit(h)?;
    }
    let mut table = create(&a.out_table)?;
    put_str(&mut table, &["variant_id", "people_missing", "filled_reference", "kept_no_depth_table",
        "kept_low_depth_or_no_gvcf_record", "kept_similar_record_nearby", "carriers", "reference_calls_before"])?;
    let mut counts = Tally::default();
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        counts.add("records", 1);
        let Some(gi) = r.format_index("GT") else {
            emit(&line)?;
            counts.add("records_without_genotypes", 1);
            continue;
        };
        let places = breakpoints(&r);
        let (start, end, kind) = span(&r);
        let id = r.id();
        // people who carry a similar record nearby
        let mut close = vec![0u64; names.len().div_ceil(64)];
        if let Some(list) = near.get(r.chrom()) {
            let reach = (end - start + 1).max(a.window);
            let from = list.partition_point(|c| c.start < start.saturating_sub(reach));
            for c in list[from..].iter().take_while(|c| c.start <= start + reach) {
                if c.id != id && c.kind == kind && similar((start, end), (c.start, c.end), a.window) {
                    for (x, y) in close.iter_mut().zip(&c.people) {
                        *x |= y;
                    }
                }
            }
        }
        let mut cells: Vec<String> = Vec::with_capacity(names.len());
        let (mut n_missing, mut filled, mut no_table, mut low, mut similar_near, mut carrier_n, mut reference) =
            (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
        for (i, cell) in r.f.iter().skip(9).enumerate() {
            let mut parts: Vec<&str> = cell.split(':').collect();
            let gt = parts.get(gi).copied().unwrap_or(".");
            if !missing(gt) {
                if carries(cell, gi) { carrier_n += 1 } else if gt.split(|c| c == '/' || c == '|').all(|x| x == "0") { reference += 1 }
                cells.push(cell.to_string());
                continue;
            }
            n_missing += 1;
            let Some(depths) = tables.get(i).copied().flatten() else {
                no_table += 1;
                cells.push(cell.to_string());
                continue;
            };
            if !places.iter().all(|p| depths.get(&(r.chrom().to_string(), *p)).copied().unwrap_or(false)) {
                low += 1;
                cells.push(cell.to_string());
                continue;
            }
            if bit(&close, i) {
                similar_near += 1;
                cells.push(cell.to_string());
                continue;
            }
            filled += 1;
            let new = gt.replace('.', "0");
            while parts.len() <= gi {
                parts.push(".");
            }
            parts[gi] = &new;
            cells.push(parts.join(":"));
        }
        for (k, n) in [("cells_missing", n_missing), ("cells_filled_reference", filled), ("cells_kept_no_depth_table", no_table),
            ("cells_kept_low_depth_or_no_gvcf_record", low), ("cells_kept_similar_record_nearby", similar_near)] {
            counts.add(k, n);
        }
        if filled > 0 {
            counts.add("records_with_a_filled_genotype", 1);
        }
        let mut f: Vec<String> = r.f.iter().take(9).map(|x| x.to_string()).collect();
        f[7] = if f[7] == "." || f[7].is_empty() { format!("TP_REF_FILLED={}", filled) } else {
            format!("{};TP_REF_FILLED={}", f[7], filled)
        };
        f.extend(cells);
        emit(&f.join("\t"))?;
        put_str(&mut table, &[&id, &n_missing.to_string(), &filled.to_string(), &no_table.to_string(), &low.to_string(),
            &similar_near.to_string(), &carrier_n.to_string(), &reference.to_string()])?;
    }
    drop(emit);
    if let Some(mut w) = plain {
        w.flush().map_err(|e| e.to_string())?;
    }
    if let Some(w) = packed {
        finish_gz(w)?;
    }
    table.flush().map_err(|e| e.to_string())?;
    let mut rows = vec![("min_depth".to_string(), a.min_depth.to_string()), ("min_gq".to_string(), a.min_gq.to_string()),
        ("need_pass".to_string(), if a.need_pass { "yes" } else { "no" }.to_string()),
        ("block_only".to_string(), if a.block_only { "yes" } else { "no" }.to_string()),
        ("window".to_string(), a.window.to_string()), ("people".to_string(), names.len().to_string()),
        ("people_with_a_depth_table".to_string(), tables.iter().filter(|t| t.is_some()).count().to_string())];
    for k in ["records", "cells_missing", "cells_filled_reference"] {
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
    use std::fs;

    #[test]
    fn breakpoints_and_similar_records() {
        let del = Rec::parse("chr1\t1000\tD\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000").unwrap();
        assert_eq!(breakpoints(&del), [1000, 2001]);
        let ins = Rec::parse("chr1\t1000\tI\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=1001;SVLEN=300").unwrap();
        assert_eq!(breakpoints(&ins), [1000, 1001]);
        let bnd = Rec::parse("chr1\t1000\tB\tN\tN[chr2:5[\t.\tPASS\tSVTYPE=BND").unwrap();
        assert_eq!(breakpoints(&bnd), [1000, 1001]);
        let written = Rec::parse("chr1\t1000\tW\tNACGT\tN\t.\tPASS\t.").unwrap();
        assert_eq!(breakpoints(&written), [1000, 1005]);
        // ends within the window
        assert!(similar((1000, 2000), (1300, 2400), 500));
        assert!(!similar((1000, 2000), (1600, 2700), 500));
        // half of the longer span shared
        assert!(similar((1000, 9000), (4000, 12000), 500));
        assert!(!similar((1000, 9000), (6000, 16000), 500));
        // points
        assert!(similar((1000, 1000), (1400, 1400), 500) && !similar((1000, 1000), (1600, 1600), 500));
        assert!(missing("./.") && missing(".") && missing(".|.") && !missing("0/.") && !missing("0/0"));
    }

    #[test]
    fn depth_from_a_gvcf_and_the_fill() {
        let dir = std::env::temp_dir().join(format!("privasv_reference_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        let head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        // D1 1000-2000: child carries; mother well covered; father thin at the right end.
        // D2 1200-2100, the same event written again: the mother carries it.
        // I1: an insertion on chrX, the father's cell is haploid.
        fs::write(f("cohort.vcf"), format!("{}\tchild\tmother\tfather\n\
            chr1\t1000\tD1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT:FT\t0/1:PASS\t./.:.\t./.:.\n\
            chr1\t1200\tD2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2100\tGT:FT\t./.:.\t0/1:PASS\t./.:.\n\
            chr1\t5000\tD3\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5200\tGT:FT\t0/1:PASS\t./.:.\t0/0:PASS\n\
            chrX\t700\tI1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=701\tGT:FT\t1:PASS\t./.:.\t.:.\n", head)).unwrap();
        fs::write(f("ids.txt"), "D1\nD3\nI1\n").unwrap();
        let gvcf = |name: &str, rows: &str| fs::write(f(name), format!("{}\tX\n{}", head, rows)).unwrap();
        let block = |c: &str, s: u64, e: u64, d: u64, filter: &str| format!(
            "{}\t{}\t.\tN\t<NON_REF>\t.\t{}\tEND={}\tGT:AD:DP:GQ:MIN_DP\t0/0:{},0:{}:40:{}\n", c, s, filter, e, d, d + 3, d);
        gvcf("mother.gvcf", &(block("chr1", 1, 1500, 30, "PASS") + "chr1\t1501\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,12:22:60\n"
            + &block("chr1", 1502, 9000, 25, "PASS") + &block("chrX", 1, 900, 28, "PASS")));
        gvcf("father.gvcf", &(block("chr1", 1, 1900, 30, "PASS") + &block("chr1", 1901, 4000, 6, "LowGQ")
            + &block("chr1", 4001, 9000, 18, "PASS") + &block("chrX", 1, 900, 14, "PASS")));
        for p in ["mother", "father"] {
            depth(DepthArgs { vcf: f("cohort.vcf"), keep_ids: Some(f("ids.txt")), gvcf: f(&format!("{}.gvcf", p)),
                person: p.into(), out: f(&format!("{}.tsv.gz", p)), counts: Some(f(&format!("{}_counts.tsv", p))) }).unwrap();
        }
        let c = fs::read_to_string(f("father_counts.tsv")).unwrap();
        assert!(c.contains("records\t3") && c.contains("places\t6") && c.contains("places_with_depth_under_10\t1"), "{}", c);
        // the kept records only, as the workflow gives them
        let kept: String = fs::read_to_string(f("cohort.vcf")).unwrap().lines().filter(|l| !l.contains("\tD2\t"))
            .map(|l| format!("{}\n", l)).collect();
        fs::write(f("kept.vcf"), kept).unwrap();
        let run = |cohort: Option<String>, out: &str| fill(FillArgs { vcf: f("kept.vcf"), cohort_vcf: cohort,
            depth: vec![f("mother.tsv.gz"), f("father.tsv.gz")], min_depth: 10, min_gq: 0, need_pass: false, block_only: false, window: 500,
            out: f(out), out_table: f("table.tsv"), counts: f("counts.tsv") }).unwrap();
        run(Some(f("cohort.vcf")), "filled.vcf");
        let text = fs::read_to_string(f("filled.vcf")).unwrap();
        let row = |id: &str| text.lines().find(|l| l.contains(&format!("\t{}\t", id))).unwrap().to_string();
        // D1: the mother carries the same event as D2, so she stays missing; the father is thin at the right end
        assert!(row("D1").ends_with("TP_REF_FILLED=0\tGT:FT\t0/1:PASS\t./.:.\t./.:."), "{}", row("D1"));
        // D3: the mother is filled; the father's own 0/0 call is left as it is
        assert!(row("D3").ends_with("TP_REF_FILLED=1\tGT:FT\t0/1:PASS\t0/0:.\t0/0:PASS"), "{}", row("D3"));
        // I1: both parents covered; the father's haploid cell becomes 0
        assert!(row("I1").ends_with("TP_REF_FILLED=2\tGT:FT\t1:PASS\t0/0:.\t0:."), "{}", row("I1"));
        assert!(text.contains("##INFO=<ID=TP_REF_FILLED"));
        let c = fs::read_to_string(f("counts.tsv")).unwrap();
        for line in ["cells_missing\t5", "cells_filled_reference\t3", "cells_kept_similar_record_nearby\t1",
            "cells_kept_low_depth_or_no_gvcf_record\t1", "people_with_a_depth_table\t2"] {
            assert!(c.lines().any(|l| l == line), "{} not in\n{}", line, c);
        }
        // without the whole cohort file the similar record D2 is not seen: the mother is filled for D1
        run(None, "filled_alone.vcf");
        assert!(fs::read_to_string(f("filled_alone.vcf")).unwrap().contains("TP_REF_FILLED=1\tGT:FT\t0/1:PASS\t0/0:.\t./.:."));
        // asking for a passed gVCF record changes nothing here; asking for depth 20 leaves the father missing on chrX
        fill(FillArgs { vcf: f("kept.vcf"), cohort_vcf: Some(f("cohort.vcf")), depth: vec![f("mother.tsv.gz"), f("father.tsv.gz")],
            min_depth: 20, min_gq: 0, need_pass: true, block_only: false, window: 500, out: f("strict.vcf.gz"), out_table: f("table.tsv"),
            counts: f("counts.tsv") }).unwrap();
        let strict = crate::io::read_lines(&f("strict.vcf.gz")).unwrap().join("\n");
        assert!(strict.contains("TP_REF_FILLED=1\tGT:FT\t1:PASS\t0/0:.\t.:."), "{}", strict);
        fs::remove_dir_all(&dir).ok();
    }
}
