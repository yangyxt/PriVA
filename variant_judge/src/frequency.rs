//! Steps 4 and 5: the frequency evidence of each record and the
//! frequency filter. Three sources, each optional except the cohort:
//!   STIX        a STIX-annotated VCF: the share of indexed samples with
//!               at least --stix-min-reads supporting reads (paired plus
//!               split; STIX_SAMPLE_DEPTH, else STIX_ONE at STIX's own
//!               threshold); sample support, not a genotype frequency
//!   gnomAD-SV   the same-allele gnomAD-SV v4.1 site from AnnotSV's user
//!               files (gnomad_sv_* columns of the collected AnnotSV table)
//!   cohort      unrelated families of this cohort carrying the record
//! STIX is not used for insertions: in the truth check of 17 November
//! 2026 it showed evidence for 0.17% of insertion carrier calls, so its
//! silence there says nothing about frequency (at 1 read or more).
//! A record is dropped when one source shows it common; a record no
//! source assessed stays (missing frequency is not proof of rarity, but
//! it is not a reason to drop either).
use crate::io::{create, field, put, put_str, read_ids, write_counts, Res, Tsv};
use crate::ped::Ped;
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Cohort counts of the family step
    #[arg(long)]
    pub cohort: String,
    /// Records to judge (the family step's kept IDs)
    #[arg(long)]
    pub keep_ids: Option<String>,
    /// Table with variant_id and gnomad_sv_* columns (collected AnnotSV)
    #[arg(long)]
    pub population: Option<String>,
    /// STIX-annotated sites VCF
    #[arg(long)]
    pub stix: Option<String>,
    /// Pedigree table: its number of families is the cohort share's
    /// denominator
    #[arg(long)]
    pub ped: String,
    /// Drop when the gnomAD-SV frequency (or the highest ancestry-group
    /// frequency with enough alleles) is above this
    #[arg(long, default_value_t = 0.01)]
    pub max_population_af: f64,
    #[arg(long, default_value_t = 2000)]
    pub min_group_an: u64,
    /// Drop when the share of STIX samples with evidence is above this
    #[arg(long, default_value_t = 0.01)]
    pub max_stix_share: f64,
    /// A STIX sample has evidence with at least this many supporting
    /// reads; above STIX's own threshold it needs STIX_SAMPLE_DEPTH
    #[arg(long, default_value_t = 1)]
    pub stix_min_reads: u64,
    /// Drop when more unrelated families than this carry the record
    #[arg(long, default_value_t = 2)]
    pub max_cohort_families: u64,
    #[arg(long)]
    pub out_table: String,
    #[arg(long)]
    pub out_ids: String,
    #[arg(long)]
    pub counts: String,
}

pub const COLUMNS: [&str; 15] = [
    "variant_id", "stix_status", "stix_samples", "stix_samples_with_evidence", "stix_share",
    "gnomad_sv_status", "gnomad_sv_af", "gnomad_sv_grpmax_af", "gnomad_sv_grpmax_an",
    "gnomad_sv_homozygotes", "gnomad_sv_an", "cohort_families_with_record",
    "cohort_family_share", "frequency_verdict", "frequency_basis",
];

/// Every indexed sample and the read count of each sample with any
/// evidence, from one STIX-annotated record (None: STIX did not assess
/// it). STIX_SAMPLE_DEPTH lists sample|reads for samples with reads; it
/// is absent when no sample has any, or when stix ran without -v.
pub fn stix_reads(r: &Rec) -> Res<Option<(u64, Option<Vec<(String, u64)>>)>> {
    let (z, o) = match (r.info_u64("STIX_ZERO"), r.info_u64("STIX_ONE")) {
        (Some(z), Some(o)) => (z, o),
        _ => return Ok(None),
    };
    let depth = match r.info("STIX_SAMPLE_DEPTH") {
        Some(d) if !d.is_empty() && d != "." => {
            let mut v = Vec::new();
            for item in d.split(',') {
                let (name, n) = item.rsplit_once('|').ok_or_else(|| {
                    format!("{}: STIX_SAMPLE_DEPTH item '{}' is not sample|reads", r.id(), item)
                })?;
                let n: u64 = n.parse().map_err(|_| format!("{}: bad read count in '{}'", r.id(), item))?;
                v.push((name.to_string(), n));
            }
            Some(v)
        }
        _ => None,
    };
    Ok(Some((z + o, depth)))
}

/// Samples assessed and samples with at least min_reads reads.
pub fn stix_counts(r: &Rec, min_reads: u64) -> Res<Option<(u64, u64)>> {
    let (total, depth) = match stix_reads(r)? {
        Some(x) => x,
        None => return Ok(None),
    };
    let one = r.info_u64("STIX_ONE").unwrap_or(0);
    let used = r.info_u64("STIX_ONE_MIN_READS").unwrap_or(1);
    let with = match depth {
        Some(v) => v.iter().filter(|x| x.1 >= min_reads).count() as u64,
        None if min_reads == used => one,
        None if one == 0 && min_reads >= used => 0,
        None => {
            return Err(format!("{}: --stix-min-reads {} needs STIX_SAMPLE_DEPTH (stix -v)", r.id(), min_reads))
        }
    };
    Ok(Some((total, with)))
}

fn num(s: &str) -> Option<f64> {
    if s.is_empty() || s == "." { None } else { s.parse().ok() }
}

pub fn run(a: Args) -> Res<()> {
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    let families = Ped::read(&a.ped)?.families.len() as u64;
    // gnomAD-SV columns, first row per record
    let wanted = ["gnomad_sv_status", "gnomad_sv_af", "gnomad_sv_grpmax_af", "gnomad_sv_grpmax_an",
        "gnomad_sv_homozygotes", "gnomad_sv_an"];
    let mut pop: HashMap<String, Vec<String>> = HashMap::new();
    if let Some(p) = &a.population {
        let mut t = Tsv::open(p)?;
        let vi = t.col("variant_id")?;
        let idx: Vec<Option<usize>> = wanted.iter().map(|n| t.opt_col(n)).collect();
        while let Some(row) = t.row()? {
            let id = field(&row, vi).to_string();
            if keep.as_ref().map_or(false, |k| !k.contains(&id)) || pop.contains_key(&id) {
                continue;
            }
            pop.insert(id, idx.iter().map(|i| i.map(|i| field(&row, i).to_string()).unwrap_or(".".into())).collect());
        }
    }
    let mut stix: HashMap<String, (u64, u64)> = HashMap::new();
    let mut stix_insertions = 0u64;
    if let Some(p) = &a.stix {
        let mut v = Vcf::open(p)?;
        while let Some(line) = v.next_line()? {
            let r = Rec::parse(&line)?;
            if r.sv_type() == "INS" {
                stix_insertions += 1;
                continue;
            }
            if let Some((total, with)) = stix_counts(&r, a.stix_min_reads)? {
                stix.insert(r.id(), (total - with, with));
            }
        }
    }
    let mut t = Tsv::open(&a.cohort)?;
    let (vi, fi) = (t.col("variant_id")?, t.col("families_with_record")?);
    let mut out = create(&a.out_table)?;
    put_str(&mut out, &COLUMNS)?;
    let mut ids = create(&a.out_ids)?;
    let mut tally: HashMap<String, u64> = HashMap::new();
    let mut judged = 0u64;
    while let Some(row) = t.row()? {
        let id = field(&row, vi).to_string();
        if keep.as_ref().map_or(false, |k| !k.contains(&id)) {
            continue;
        }
        judged += 1;
        let fams: u64 = field(&row, fi).parse().unwrap_or(0);
        let fam_share = if families > 0 { fams as f64 / families as f64 } else { 0.0 };
        let (st_status, st_n, st_with, st_share) = match stix.get(&id) {
            Some((z, o)) if z + o > 0 => ("assessed", (z + o).to_string(), o.to_string(), *o as f64 / (z + o) as f64),
            _ => ("not_assessed", ".".to_string(), ".".to_string(), f64::NAN),
        };
        let p = pop.get(&id).cloned().unwrap_or_else(|| vec![".".to_string(); wanted.len()]);
        let g_status = if p[0] == "." { "not_assessed".to_string() } else { p[0].clone() };
        let g_af = num(&p[1]);
        let g_grp = num(&p[2]).filter(|_| num(&p[3]).map_or(false, |an| an >= a.min_group_an as f64));
        let g_max = match (g_af, g_grp) { (Some(x), Some(y)) => Some(x.max(y)), (x, y) => x.or(y) };
        let mut reasons = Vec::new();
        if g_status == "matched" && g_max.map_or(false, |x| x > a.max_population_af) {
            reasons.push("common_in_gnomad_sv");
        }
        if st_status == "assessed" && st_share > a.max_stix_share {
            reasons.push("common_in_stix");
        }
        if fams > a.max_cohort_families {
            reasons.push("recurrent_in_cohort");
        }
        let assessed: Vec<&str> = [
            (st_status == "assessed", "stix"),
            (g_status != "not_assessed", "gnomad_sv"),
            (true, "cohort"),
        ].iter().filter(|x| x.0).map(|x| x.1).collect();
        let verdict = if reasons.is_empty() { "kept" } else { "dropped" };
        *tally.entry(if reasons.is_empty() { "kept".to_string() } else { format!("dropped:{}", reasons.join("+")) }).or_default() += 1;
        if reasons.is_empty() {
            writeln!(ids, "{}", id).map_err(|e| e.to_string())?;
        }
        let share = if st_share.is_nan() { ".".to_string() } else { format!("{:.4}", st_share) };
        put(&mut out, &[id, st_status.into(), st_n, st_with, share, g_status,
            p[1].clone(), p[2].clone(), p[3].clone(), p[4].clone(), p[5].clone(),
            fams.to_string(), format!("{:.4}", fam_share), verdict.into(),
            if reasons.is_empty() { format!("assessed_by:{}", assessed.join("+")) } else { reasons.join("+") }])?;
    }
    out.flush().map_err(|e| e.to_string())?;
    ids.flush().map_err(|e| e.to_string())?;
    let mut counts = vec![
        ("records_judged".to_string(), judged.to_string()),
        ("stix_records_in_file".to_string(), stix.len().to_string()),
        ("stix_insertions_not_used".to_string(), stix_insertions.to_string()),
        ("gnomad_sv_records_in_table".to_string(), pop.len().to_string()),
        ("max_population_af".to_string(), a.max_population_af.to_string()),
        ("max_stix_share".to_string(), a.max_stix_share.to_string()),
        ("stix_min_reads".to_string(), a.stix_min_reads.to_string()),
        ("max_cohort_families".to_string(), a.max_cohort_families.to_string()),
    ];
    let mut v: Vec<_> = tally.into_iter().collect();
    v.sort();
    counts.extend(v.into_iter().map(|(k, n)| (k, n.to_string())));
    write_counts(&a.counts, &counts)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(info: &str) -> String {
        format!("chr1\t100\tSV1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=900;{}", info)
    }

    #[test]
    fn stix_threshold_from_sample_depth() {
        let l = rec("STIX_ZERO=101;STIX_ONE=3;STIX_ONE_MIN_READS=1;STIX_SAMPLE_DEPTH=NA1|1,NA2|4,HG3|2");
        let r = Rec::parse(&l).unwrap();
        assert_eq!(stix_counts(&r, 1).unwrap(), Some((104, 3)));
        assert_eq!(stix_counts(&r, 2).unwrap(), Some((104, 2)));
        assert_eq!(stix_counts(&r, 5).unwrap(), Some((104, 0)));
    }

    #[test]
    fn stix_without_sample_depth() {
        let none = rec("STIX_ZERO=104;STIX_ONE=0");
        assert_eq!(stix_counts(&Rec::parse(&none).unwrap(), 3).unwrap(), Some((104, 0)));
        let some = rec("STIX_ZERO=100;STIX_ONE=4");
        let r = Rec::parse(&some).unwrap();
        assert_eq!(stix_counts(&r, 1).unwrap(), Some((104, 4)));
        assert!(stix_counts(&r, 2).is_err());
        let not = "chr1\t100\tSV1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=900";
        assert_eq!(stix_counts(&Rec::parse(not).unwrap(), 1).unwrap(), None);
    }
}
