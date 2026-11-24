//! Calibration of STIX evidence against a truth call set: genotypes of
//! the indexed samples in a public SV call set (for the 1000 Genomes
//! index, the 1000 Genomes high-coverage SV call set of Byrska-Bishop et
//! al. 2022) and STIX's read counts at the same sites (stix -v). For
//! each read threshold, SV type and size class it counts truth carriers
//! with evidence (sensitivity), truth non-carriers with evidence (false
//! evidence), and the frequency rule: sites whose share of samples with
//! evidence is above --max-stix-share, against truth sites whose
//! population frequency (INFO/AF of the whole call set) is above
//! --max-population-af. A truly rare site the rule calls common is a
//! false drop; a truly common site it calls common is a true drop.
use crate::frequency::stix_reads;
use crate::gt;
use crate::io::{create, put, put_str, write_counts, Res};
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{BTreeMap, HashMap};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// STIX-annotated sites of the truth set (stix -v)
    #[arg(long)]
    pub stix: String,
    /// Truth VCF: genotypes of the indexed samples; INFO/AF of the whole
    /// call set
    #[arg(long)]
    pub truth: String,
    /// Read thresholds from 1 to this
    #[arg(long, default_value_t = 10)]
    pub max_reads: u64,
    #[arg(long, default_value_t = 0.01)]
    pub max_stix_share: f64,
    #[arg(long, default_value_t = 0.01)]
    pub max_population_af: f64,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

pub const COLUMNS: [&str; 16] = [
    "sv_type", "size_class", "min_reads", "sites", "carrier_calls",
    "carrier_calls_with_evidence", "sensitivity", "noncarrier_calls",
    "noncarrier_calls_with_evidence", "false_evidence_rate",
    "truth_common_sites", "truth_common_called_common", "true_drop_rate",
    "truth_rare_sites", "truth_rare_called_common", "false_drop_rate",
];

#[derive(Default, Clone, Debug, PartialEq)]
pub struct Tally {
    pub sites: u64,
    pub car: u64,
    pub car_ev: u64,
    pub non: u64,
    pub non_ev: u64,
    pub common: u64,
    pub common_called: u64,
    pub rare: u64,
    pub rare_called: u64,
}

pub fn size_class(len: u64) -> &'static str {
    match len {
        0..=49 => "under_50",
        50..=499 => "50-499",
        500..=4999 => "500-4999",
        _ => "5000_or_more",
    }
}

/// One truth site: calls are (complete, carrier, reads) per sample;
/// total is every indexed sample; reads_all the read count of every
/// sample STIX saw with evidence.
pub fn add_site(t: &mut Tally, min_reads: u64, calls: &[(bool, u64)], reads_all: &[u64],
                total: u64, af: f64, max_share: f64, max_af: f64) {
    t.sites += 1;
    for &(carrier, reads) in calls {
        if carrier {
            t.car += 1;
            t.car_ev += (reads >= min_reads) as u64;
        } else {
            t.non += 1;
            t.non_ev += (reads >= min_reads) as u64;
        }
    }
    let with = reads_all.iter().filter(|&&r| r >= min_reads).count() as f64;
    let called = total > 0 && with / total as f64 > max_share;
    if af > max_af {
        t.common += 1;
        t.common_called += called as u64;
    } else {
        t.rare += 1;
        t.rare_called += called as u64;
    }
}

fn rate(a: u64, b: u64) -> String {
    if b == 0 { ".".into() } else { format!("{:.4}", a as f64 / b as f64) }
}

fn key(r: &Rec) -> String {
    format!("{}:{}:{}", r.chrom(), r.pos(), r.raw_id())
}

pub fn run(a: Args) -> Res<()> {
    // STIX: every sample assessed, and sample -> reads for samples with any
    let mut stix: HashMap<String, (u64, HashMap<String, u64>)> = HashMap::new();
    let mut v = Vcf::open(&a.stix)?;
    while let Some(line) = v.next_line()? {
        let r = Rec::parse(&line)?;
        if let Some((total, depth)) = stix_reads(&r)? {
            let one = r.info_u64("STIX_ONE").unwrap_or(0);
            if depth.is_none() && one > 0 {
                return Err(format!("{}: no STIX_SAMPLE_DEPTH; run stix with -v", r.id()));
            }
            stix.insert(key(&r), (total, depth.unwrap_or_default().into_iter().collect()));
        }
    }
    let mut t = Vcf::open(&a.truth)?;
    let samples = t.samples.clone();
    let mut tally: BTreeMap<(String, String, u64), Tally> = BTreeMap::new();
    let (mut read, mut matched, mut no_af, mut other_type) = (0u64, 0u64, 0u64, 0u64);
    let mut totals: BTreeMap<u64, u64> = BTreeMap::new();
    let mut unknown_samples = 0u64;
    let known: std::collections::HashSet<&String> = samples.iter().collect();
    while let Some(line) = t.next_line()? {
        let r = Rec::parse(&line)?;
        read += 1;
        let ty = r.sv_type();
        if !["DEL", "DUP", "INV", "INS"].contains(&ty.as_str()) {
            other_type += 1;
            continue;
        }
        let (total, reads) = match stix.get(&key(&r)) {
            Some(x) => x,
            None => continue,
        };
        let af = match r.info("AF").and_then(|x| x.split(',').next()).and_then(|x| x.parse::<f64>().ok()) {
            Some(x) => x,
            None => {
                no_af += 1;
                continue;
            }
        };
        matched += 1;
        *totals.entry(*total).or_default() += 1;
        unknown_samples += reads.keys().filter(|s| !known.contains(s)).count() as u64;
        let len = if ty == "INS" {
            r.info("SVLEN").and_then(|x| x.split(',').next()).and_then(|x| x.trim_start_matches('-').parse().ok()).unwrap_or(0)
        } else {
            r.end().saturating_sub(r.pos())
        };
        let gi = r.format_index("GT").ok_or_else(|| format!("{}: no GT", r.id()))?;
        let mut calls = Vec::new();
        for (i, s) in samples.iter().enumerate() {
            let g = gt::parse(r.sample_value(i, gi).unwrap_or("."));
            if gt::complete(&g) {
                calls.push((gt::carrier(&g), *reads.get(s).unwrap_or(&0)));
            }
        }
        let reads_all: Vec<u64> = reads.values().cloned().collect();
        for mr in 1..=a.max_reads {
            for (tt, sc) in [(ty.as_str(), size_class(len)), (ty.as_str(), "all"), ("all", size_class(len)), ("all", "all")] {
                let e = tally.entry((tt.to_string(), sc.to_string(), mr)).or_default();
                add_site(e, mr, &calls, &reads_all, *total, af, a.max_stix_share, a.max_population_af);
            }
        }
    }
    let mut out = create(&a.out)?;
    put_str(&mut out, &COLUMNS)?;
    for ((ty, sc, mr), x) in &tally {
        put(&mut out, &[ty.clone(), sc.clone(), mr.to_string(), x.sites.to_string(),
            x.car.to_string(), x.car_ev.to_string(), rate(x.car_ev, x.car),
            x.non.to_string(), x.non_ev.to_string(), rate(x.non_ev, x.non),
            x.common.to_string(), x.common_called.to_string(), rate(x.common_called, x.common),
            x.rare.to_string(), x.rare_called.to_string(), rate(x.rare_called, x.rare)])?;
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut counts = vec![
        ("stix_sites".to_string(), stix.len().to_string()),
        ("truth_records_read".to_string(), read.to_string()),
        ("truth_records_other_type".to_string(), other_type.to_string()),
        ("truth_records_without_af".to_string(), no_af.to_string()),
        ("truth_sites_matched".to_string(), matched.to_string()),
        ("truth_samples".to_string(), samples.len().to_string()),
        ("stix_samples_in_evidence_not_in_truth".to_string(), unknown_samples.to_string()),
        ("max_stix_share".to_string(), a.max_stix_share.to_string()),
        ("max_population_af".to_string(), a.max_population_af.to_string()),
    ];
    counts.extend(totals.into_iter().map(|(k, n)| (format!("sites_with_{}_stix_samples", k), n.to_string())));
    write_counts(&a.counts, &counts)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tally_counts_evidence_and_drops() {
        let mut t = Tally::default();
        // a rare site: one carrier with 5 reads, two non-carriers with 1
        // and 0 reads; 4 samples assessed in all
        let calls = [(true, 5), (false, 1), (false, 0)];
        add_site(&mut t, 2, &calls, &[5, 1], 4, 0.001, 0.30, 0.01);
        assert_eq!((t.car, t.car_ev, t.non, t.non_ev), (1, 1, 2, 0));
        // 1 of 4 samples with 2+ reads: share 0.25, not above 0.30
        assert_eq!((t.rare, t.rare_called), (1, 0));
        let mut u = Tally::default();
        add_site(&mut u, 1, &calls, &[5, 1], 4, 0.001, 0.30, 0.01);
        // 2 of 4 with 1+ read: share 0.5, a false drop
        assert_eq!((u.non_ev, u.rare_called), (1, 1));
        assert_eq!(size_class(49), "under_50");
        assert_eq!(size_class(5000), "5000_or_more");
    }
}
