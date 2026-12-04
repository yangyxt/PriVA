//! Steps 4 and 5: the frequency evidence of each record and the
//! frequency filter. Three sources, each optional except the cohort:
//!   STIX        a STIX-annotated VCF: the share of indexed samples with
//!               at least --stix-min-reads supporting reads (paired plus
//!               split; STIX_SAMPLE_DEPTH, else STIX_ONE at STIX's own
//!               threshold); sample support, not a genotype frequency
//!   gnomAD-SV   the same-allele gnomAD-SV v4.1 site from AnnotSV's user
//!               files (gnomad_sv_* columns of the collected AnnotSV table)
//!   cohort      unrelated families of this cohort carrying the record
//! More STIX sample sets (--stix-sets, 23 November 2026) can be given
//! beside --stix, one STIX VCF per set: each has its own read limit, the
//! SV types its evidence can judge, the people its samples stand for (a
//! person with two entries counts once; only counted people enter) and a
//! role. A set with role "filter" drops a record like --stix does; a set
//! with role "report" only adds its columns: the people assessed, those
//! with evidence, their share, and the chance (binomial upper tail, as
//! PriVA's tests) of at least that many if the true share were the limit.
//! STIX is not used for insertions: in the truth check of 17 November
//! 2026 it showed evidence for 0.17% of insertion carrier calls, so its
//! silence there says nothing about frequency (at 1 read or more).
//! A record is dropped when one source shows it common; a record no
//! source assessed stays (missing frequency is not proof of rarity, but
//! it is not a reason to drop either).
//! Since 23 November 2026 (user: "after the STIX annotations, we can
//! perform the PAF based filtration again (5%), this time include the STIX
//! annotations") the step also takes the table of the population filter
//! (--population-filter), which ran before STIX: its verdict is applied
//! again here (common_in_databases) and replaces this step's own gnomAD-SV
//! test, and its highest value is carried into the table. STIX counts
//! people with evidence, not alleles: with --stix-frequency-unit alleles
//! the share of people is turned into an allele frequency (1 - sqrt(1 -
//! share), Hardy-Weinberg) before it is compared with the limit, so that
//! STIX and the databases are held to the same allele frequency.
//! Since the workflow of 23 November 2026 (user: "secondary PAF filter is
//! only focused on the STIX annotations"; "STIX output are parsed to grab
//! ... the sample count carrying the SV event and sample count dont.
//! Perform binomial test as well"):
//!   --decide-by   names the tests that may drop a record; the SV workflow
//!                 gives 'stix', so the databases (judged before STIX) and
//!                 the cohort's own families are reported, not judged again
//!   --stix-test binomial (the default)  STIX gives no genotypes, so there
//!                 is no allele count: the people with evidence among the
//!                 people assessed are tested against the share of people
//!                 the limit stands for (PriVA's upper-tail test, level
//!                 --stix-alpha); 'value' compares the share itself
//!   the sets with role "filter" are pooled into one test: their people
//!                 are added (a person may be counted in one of them only;
//!                 mark the others 'no' in the people tables), so the long
//!                 reads and the short reads of other people judge together
//! Since privasv 0.27.0 (1 December 2026; user: "STIX frequency should
//! always be prioritized to be used everywhere possible", then "Yes, as
//! proposed": STIX first at 50 bases and over, gnomAD's exact-allele value
//! first below 50) the table also carries what the class step needs to
//! choose its frequency source per record:
//!   record_type, record_size, record_notation  from --records-vcf (the
//!                 cohort VCF), read as CADD-SV's input reads them; notation
//!                 written_out, symbolic or breakend; size '.' when the
//!                 record gives none (a breakend, an insertion of unknown
//!                 size)
//!   gnomad_allele_*  gnomAD's own allele (genome and exome added) from the
//!                 population filter's table; not_assessed without it
use crate::io::{create, field, put, put_str, read_ids, write_counts, Res, Tsv};
use crate::ped::Ped;
use crate::population::{allele_frequency_of_people_share, own_allele_cells, people_share_of_allele_frequency,
    OWN_ALLELE_COLUMNS};
use crate::sv::upper;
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
    /// More STIX sample sets: table with the columns set, role (filter or
    /// report), min_reads, types (for example DEL,DUP,INV,INS), people
    /// (table with the columns sample, person, counted, or "." when every
    /// sample is its own person and counts) and vcf
    #[arg(long)]
    pub stix_sets: Option<String>,
    /// Pedigree table: its number of families is the cohort share's
    /// denominator
    #[arg(long)]
    pub ped: String,
    /// The records' VCF (the cohort VCF): each record's type, size and
    /// notation for the class step's choice of frequency source
    #[arg(long)]
    pub records_vcf: Option<String>,
    /// Drop when the gnomAD-SV frequency (or the highest ancestry-group
    /// frequency with enough alleles) is above this
    #[arg(long, default_value_t = 0.01)]
    pub max_population_af: f64,
    #[arg(long, default_value_t = 2000)]
    pub min_group_an: u64,
    /// Table of the population filter (population-filter): a record it
    /// dropped is dropped here too, and this step's own gnomAD-SV test is
    /// left to it
    #[arg(long)]
    pub population_filter: Option<String>,
    /// Drop when STIX's value is above this
    #[arg(long, default_value_t = 0.01)]
    pub max_stix_frequency: f64,
    /// What --max-stix-frequency is compared with: people (the share of
    /// people with evidence) or alleles (that share as an allele frequency)
    #[arg(long, default_value = "people")]
    pub stix_frequency_unit: String,
    /// A STIX sample has evidence with at least this many supporting
    /// reads; above STIX's own threshold it needs STIX_SAMPLE_DEPTH
    #[arg(long, default_value_t = 1)]
    pub stix_min_reads: u64,
    /// Drop when more unrelated families than this carry the record
    #[arg(long, default_value_t = 2)]
    pub max_cohort_families: u64,
    /// The tests that may drop a record, joined by ',': stix (--stix and
    /// the sets with role filter), gnomad_sv (this step's own test, used
    /// without --population-filter), population_filter (its verdict
    /// again), cohort (--max-cohort-families)
    #[arg(long, default_value = "stix,gnomad_sv,population_filter,cohort")]
    pub decide_by: String,
    /// binomial: the people with evidence are tested against the limit
    /// (PriVA's upper-tail test); value: their share is compared with it
    #[arg(long, default_value = "binomial", value_parser = ["binomial", "value"])]
    pub stix_test: String,
    /// The binomial test's level (PriVA's BA1: 0.01)
    #[arg(long, default_value_t = 0.01)]
    pub stix_alpha: f64,
    #[arg(long)]
    pub out_table: String,
    #[arg(long)]
    pub out_ids: String,
    #[arg(long)]
    pub counts: String,
}

pub const COLUMNS: [&str; 19] = [
    "variant_id", "stix_status", "stix_samples", "stix_samples_with_evidence", "stix_share",
    "gnomad_sv_status", "gnomad_sv_af", "gnomad_sv_grpmax_af", "gnomad_sv_grpmax_an",
    "gnomad_sv_homozygotes", "gnomad_sv_an", "cohort_families_with_record",
    "cohort_family_share", "frequency_verdict", "frequency_basis",
    "stix_allele_frequency", "population_basis", "population_max_af", "population_max_source",
];

/// The record's own facts, for the class step's choice of frequency source.
pub const RECORD_COLUMNS: [&str; 3] = ["record_type", "record_size", "record_notation"];

/// A record's type, size and notation (written_out, symbolic, breakend),
/// read as CADD-SV's input reads type and size; size '.' when the record
/// gives none.
pub fn record_facts(r: &Rec) -> [String; 3] {
    let alt = r.alt();
    let svtype = r.info("SVTYPE");
    let iv = crate::cadd_sv::interval(r.chrom(), r.pos() as i64, r.reference(), alt, svtype, r.info("SVLEN"),
        r.info("END"));
    let breakend = svtype == Some("BND") || alt.contains('[') || alt.contains(']');
    let notation = if breakend { "breakend" } else if alt.starts_with('<') { "symbolic" } else { "written_out" };
    let ty = if breakend { "BND".to_string() } else if iv.sv_type.is_empty() { ".".to_string() } else { iv.sv_type };
    [ty, iv.size.map_or(".".to_string(), |s| s.to_string()), notation.to_string()]
}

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

/// Columns each STIX set adds to the table.
pub const SET_COLUMNS: [&str; 6] = ["status", "people", "people_with_evidence", "share", "p_above_limit",
    "allele_frequency"];
/// The sets with role filter, pooled: their names, the people assessed and
/// those with evidence, their share, the test's chance and the share as an
/// allele frequency.
pub const POOLED_COLUMNS: [&str; 6] = ["stix_pooled_sets", "stix_pooled_people", "stix_pooled_people_with_evidence",
    "stix_pooled_share", "stix_pooled_p_above_limit", "stix_pooled_allele_frequency"];

/// One extra STIX sample set.
struct StixSet {
    name: String,
    drops: bool,
    min_reads: u64,
    /// record ID: people assessed and people with evidence
    counts: HashMap<String, (u64, u64)>,
    other_types: u64,
    /// the people that count, when the set has a people table
    counted: Option<HashSet<String>>,
}

/// Sets that judge together must not count a person twice.
fn check_pooled(sets: &[StixSet]) -> Res<()> {
    let judging: Vec<&StixSet> = sets.iter().filter(|s| s.drops).collect();
    if judging.len() < 2 {
        return Ok(());
    }
    let mut owner: HashMap<&String, &str> = HashMap::new();
    for s in judging {
        let people = s.counted.as_ref().ok_or(format!("STIX set {} judges together with another set, so it needs a \
            people table (sample, person, counted)", s.name))?;
        for person in people {
            if let Some(first) = owner.insert(person, &s.name) {
                return Err(format!("person {} is counted in the STIX sets {} and {}: mark the person 'no' in one of \
                    the people tables", person, first, s.name));
            }
        }
    }
    Ok(())
}

/// The people the samples of a set stand for.
pub struct People {
    /// sample to person; None: the person does not count
    of: HashMap<String, Option<String>>,
    /// people that count
    counted: u64,
}

impl People {
    fn new(rows: Vec<(String, String, bool)>) -> Res<People> {
        let mut of = HashMap::new();
        let mut counted = HashSet::new();
        for (sample, person, counts) in rows {
            if counts {
                counted.insert(person.clone());
            }
            if of.insert(sample.clone(), counts.then_some(person)).is_some() {
                return Err(format!("sample {} is in the people table twice", sample));
            }
        }
        Ok(People { of, counted: counted.len() as u64 })
    }
}

fn people_of(path: &str) -> Res<Option<People>> {
    if path == "." {
        return Ok(None);
    }
    let mut t = Tsv::open(path)?;
    let (s, p, c) = (t.col("sample")?, t.col("person")?, t.col("counted")?);
    let mut rows = Vec::new();
    while let Some(r) = t.row()? {
        let counts = match field(&r, c) {
            "yes" => true,
            "no" => false,
            x => return Err(format!("{}: counted must be yes or no, not '{}'", path, x)),
        };
        rows.push((field(&r, s).to_string(), field(&r, p).to_string(), counts));
    }
    People::new(rows).map(Some).map_err(|e| format!("{}: {}", path, e))
}

/// People assessed and people with at least min_reads reads. A person
/// with several samples (entries) is assessed once, by any of them. The
/// people table must list exactly the samples of the set: with another
/// table the evidence would silently be read as none.
pub fn people_counts(r: &Rec, min_reads: u64, people: &Option<People>) -> Res<Option<(u64, u64)>> {
    let people = match people {
        None => return stix_counts(r, min_reads),
        Some(p) => p,
    };
    let (total, depth) = match stix_reads(r)? {
        Some(x) => x,
        None => return Ok(None),
    };
    let used = r.info_u64("STIX_ONE_MIN_READS").unwrap_or(1);
    let depth = depth.unwrap_or_default();
    if depth.is_empty() && r.info_u64("STIX_ONE").unwrap_or(0) > 0 {
        return Err(format!("{}: a STIX set with a people table needs STIX_SAMPLE_DEPTH (stix -v)", r.id()));
    }
    if min_reads < used {
        return Err(format!("{}: min_reads {} is below STIX's own limit {}", r.id(), min_reads, used));
    }
    if total as usize != people.of.len() {
        return Err(format!("{}: {} STIX samples, but the people table lists {}", r.id(), total, people.of.len()));
    }
    let mut with: HashSet<&String> = HashSet::new();
    for (sample, reads) in &depth {
        match people.of.get(sample) {
            None => return Err(format!("{}: STIX sample {} is not in the people table", r.id(), sample)),
            Some(Some(person)) if *reads >= min_reads => {
                with.insert(person);
            }
            _ => {}
        }
    }
    Ok(Some((people.counted, with.len() as u64)))
}

fn read_sets(path: &str) -> Res<Vec<StixSet>> {
    let mut t = Tsv::open(path)?;
    let ix: Vec<usize> = ["set", "role", "min_reads", "types", "people", "vcf"]
        .iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
    let mut sets: Vec<StixSet> = Vec::new();
    while let Some(row) = t.row()? {
        let f = |i: usize| field(&row, ix[i]).to_string();
        let (name, role) = (f(0), f(1));
        if sets.iter().any(|x| x.name == name) || name.is_empty() || name.contains(|c: char| !c.is_ascii_alphanumeric() && c != '_') {
            return Err(format!("{}: STIX set name '{}' is empty, repeated or has other characters than letters, digits and _", path, name));
        }
        if role != "filter" && role != "report" {
            return Err(format!("{}: role of {} must be filter or report, not '{}'", path, name, role));
        }
        let min_reads: u64 = f(2).parse().map_err(|_| format!("{}: min_reads of {} is not a number", path, name))?;
        let types: HashSet<String> = f(3).split(',').map(|x| x.trim().to_string()).collect();
        let people = people_of(&f(4))?;
        let mut v = Vcf::open(&f(5))?;
        let counted = people.as_ref().map(|p| p.of.values().flatten().cloned().collect());
        let mut set = StixSet { name, drops: role == "filter", min_reads, counts: HashMap::new(), other_types: 0,
            counted };
        while let Some(line) = v.next_line()? {
            let r = Rec::parse(&line)?;
            if !types.contains(r.sv_type().as_str()) {
                set.other_types += 1;
                continue;
            }
            if let Some(c) = people_counts(&r, min_reads, &people)? {
                set.counts.insert(r.id(), c);
            }
        }
        sets.push(set);
    }
    check_pooled(&sets)?;
    Ok(sets)
}

pub fn run(a: Args) -> Res<()> {
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    let alleles = match a.stix_frequency_unit.as_str() {
        "alleles" => true,
        "people" => false,
        x => return Err(format!("--stix-frequency-unit must be people or alleles, not '{}'", x)),
    };
    // what STIX's share of people is compared with, and the share of
    // people the limit stands for (for the chance column of the sets)
    let stix_value = |share: f64| if alleles { allele_frequency_of_people_share(share) } else { share };
    let people_limit = if alleles { people_share_of_allele_frequency(a.max_stix_frequency) } else { a.max_stix_frequency };
    let by: HashSet<&str> = a.decide_by.split(',').map(str::trim).filter(|x| !x.is_empty()).collect();
    if let Some(x) = by.iter().find(|x| !["stix", "gnomad_sv", "population_filter", "cohort"].contains(*x)) {
        return Err(format!("--decide-by: '{}' is not one of stix, gnomad_sv, population_filter, cohort", x));
    }
    if !(a.stix_alpha > 0.0 && a.stix_alpha < 1.0) {
        return Err("--stix-alpha must be between 0 and 1".into());
    }
    // whether k people with evidence among n support a share above the limit
    let stix_common = |k: u64, n: u64| -> bool {
        if a.stix_test == "binomial" {
            k > 0 && upper(k, n, people_limit) <= a.stix_alpha
        } else {
            stix_value(k as f64 / n as f64) > a.max_stix_frequency
        }
    };
    // the population filter's verdict, basis, highest value and its source,
    // and gnomAD's own allele (a table made before privasv 0.27.0 has none)
    let mut filtered: HashMap<String, [String; 4]> = HashMap::new();
    let mut own: HashMap<String, Vec<String>> = HashMap::new();
    if let Some(p) = &a.population_filter {
        let mut t = Tsv::open(p)?;
        let c: Vec<usize> = ["variant_id", "population_verdict", "population_basis", "population_max_af",
            "population_max_source"].iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
        let oc: Vec<Option<usize>> = OWN_ALLELE_COLUMNS.iter().map(|n| t.opt_col(n)).collect();
        while let Some(row) = t.row()? {
            let verdict = field(&row, c[1]);
            if verdict != "kept" && verdict != "dropped" {
                return Err(format!("{}: population_verdict '{}' is neither kept nor dropped", p, verdict));
            }
            filtered.insert(field(&row, c[0]).to_string(), std::array::from_fn(|i| field(&row, c[i + 1]).to_string()));
            if oc[0].is_some() {
                own.insert(field(&row, c[0]).to_string(),
                    oc.iter().map(|i| i.map_or(".".to_string(), |i| field(&row, i).to_string())).collect());
            }
        }
    }
    // each record's type, size and notation
    let mut facts: HashMap<String, [String; 3]> = HashMap::new();
    if let Some(p) = &a.records_vcf {
        let mut v = Vcf::open(p)?;
        while let Some(line) = v.next_line()? {
            let r = Rec::parse(&line)?;
            let id = r.id();
            if keep.as_ref().is_some_and(|k| !k.contains(&id)) {
                continue;
            }
            facts.insert(id, record_facts(&r));
        }
    }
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
    let sets: Vec<StixSet> = match &a.stix_sets { Some(p) => read_sets(p)?, None => Vec::new() };
    let mut t = Tsv::open(&a.cohort)?;
    let (vi, fi) = (t.col("variant_id")?, t.col("families_with_record")?);
    let mut out = create(&a.out_table)?;
    let set_columns: Vec<String> = sets.iter()
        .flat_map(|s| SET_COLUMNS.iter().map(move |c| format!("stix_{}_{}", s.name, c)))
        .collect();
    let pooled_columns: &[&str] = if sets.is_empty() { &[] } else { &POOLED_COLUMNS };
    let columns: Vec<&str> = COLUMNS.iter().copied().chain(RECORD_COLUMNS).chain(OWN_ALLELE_COLUMNS)
        .chain(set_columns.iter().map(String::as_str)).chain(pooled_columns.iter().copied()).collect();
    put_str(&mut out, &columns)?;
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
        let by_databases = filtered.get(&id);
        if a.population_filter.is_some() {
            match by_databases {
                Some(v) if v[0] == "dropped" => {
                    if by.contains("population_filter") {
                        reasons.push("common_in_databases".to_string());
                    }
                }
                Some(_) => {}
                None => return Err(format!("{} is not in the population filter's table", id)),
            }
        } else if by.contains("gnomad_sv") && g_status == "matched" && g_max.map_or(false, |x| x > a.max_population_af) {
            reasons.push("common_in_gnomad_sv".to_string());
        }
        if by.contains("stix") && stix.get(&id).is_some_and(|(z, o)| z + o > 0 && stix_common(*o, z + o)) {
            reasons.push("common_in_stix".to_string());
        }
        let (mut pool_n, mut pool_k, mut pool_names): (u64, u64, Vec<&str>) = (0, 0, Vec::new());
        let mut set_values: Vec<String> = Vec::new();
        for s in &sets {
            match s.counts.get(&id) {
                Some((n, k)) if *n > 0 => {
                    let share = *k as f64 / *n as f64;
                    set_values.extend(["assessed".to_string(), n.to_string(), k.to_string(), format!("{:.4}", share),
                        format!("{:.4e}", upper(*k, *n, people_limit)),
                        format!("{:.4}", allele_frequency_of_people_share(share))]);
                    if s.drops {
                        pool_n += *n;
                        pool_k += *k;
                        pool_names.push(&s.name);
                    }
                }
                _ => set_values.extend(["not_assessed".to_string(), ".".into(), ".".into(), ".".into(), ".".into(),
                    ".".into()]),
            }
        }
        if !sets.is_empty() {
            if pool_n > 0 {
                let share = pool_k as f64 / pool_n as f64;
                set_values.extend([pool_names.join("+"), pool_n.to_string(), pool_k.to_string(), format!("{:.4}", share),
                    format!("{:.4e}", upper(pool_k, pool_n, people_limit)),
                    format!("{:.4}", allele_frequency_of_people_share(share))]);
                if by.contains("stix") && stix_common(pool_k, pool_n) {
                    reasons.push(format!("common_in_stix_{}", pool_names.join("_and_")));
                }
            } else {
                set_values.extend(vec![".".to_string(); POOLED_COLUMNS.len()]);
            }
        }
        if by.contains("cohort") && fams > a.max_cohort_families {
            reasons.push("recurrent_in_cohort".to_string());
        }
        let mut assessed: Vec<String> = [
            (st_status == "assessed", "stix"),
            (g_status != "not_assessed", "gnomad_sv"),
            (by_databases.is_some_and(|v| v[1].starts_with("assessed_by:")), "databases"),
        ].iter().filter(|x| x.0).map(|x| x.1.to_string()).collect();
        assessed.extend(sets.iter().filter(|s| s.drops && s.counts.get(&id).is_some_and(|c| c.0 > 0))
            .map(|s| format!("stix_{}", s.name)));
        assessed.push("cohort".to_string());
        let verdict = if reasons.is_empty() { "kept" } else { "dropped" };
        *tally.entry(if reasons.is_empty() { "kept".to_string() } else { format!("dropped:{}", reasons.join("+")) }).or_default() += 1;
        if reasons.is_empty() {
            writeln!(ids, "{}", id).map_err(|e| e.to_string())?;
        }
        let share = if st_share.is_nan() { ".".to_string() } else { format!("{:.4}", st_share) };
        let stix_af = if st_share.is_nan() { ".".to_string() }
            else { format!("{:.4}", allele_frequency_of_people_share(st_share)) };
        let from_filter = |i: usize| by_databases.map_or(".".to_string(), |v| v[i].clone());
        let mut row = vec![id, st_status.into(), st_n, st_with, share, g_status,
            p[1].clone(), p[2].clone(), p[3].clone(), p[4].clone(), p[5].clone(),
            fams.to_string(), format!("{:.4}", fam_share), verdict.into(),
            if reasons.is_empty() { format!("assessed_by:{}", assessed.join("+")) } else { reasons.join("+") },
            stix_af, from_filter(1), from_filter(2), from_filter(3)];
        let fact = facts.get(&row[0]);
        *tally.entry(format!("record_notation:{}", fact.map_or("unknown", |f| f[2].as_str()))).or_default() += 1;
        row.extend(fact.cloned().unwrap_or_else(|| [".".into(), ".".into(), ".".into()]));
        match own.get(&row[0]) {
            Some(cells) => row.extend(cells.iter().cloned()),
            None => row.extend(own_allele_cells(None)),
        }
        row.extend(set_values);
        put(&mut out, &row)?;
    }
    out.flush().map_err(|e| e.to_string())?;
    ids.flush().map_err(|e| e.to_string())?;
    let mut counts = vec![
        ("records_judged".to_string(), judged.to_string()),
        ("stix_records_in_file".to_string(), stix.len().to_string()),
        ("stix_insertions_not_used".to_string(), stix_insertions.to_string()),
        ("gnomad_sv_records_in_table".to_string(), pop.len().to_string()),
        ("max_population_af".to_string(), a.max_population_af.to_string()),
        ("max_stix_frequency".to_string(), a.max_stix_frequency.to_string()),
        ("stix_frequency_unit".to_string(), a.stix_frequency_unit.clone()),
        ("population_filter_table_given".to_string(), if a.population_filter.is_some() { "yes" } else { "no" }.to_string()),
        ("stix_min_reads".to_string(), a.stix_min_reads.to_string()),
        ("max_cohort_families".to_string(), a.max_cohort_families.to_string()),
        ("decide_by".to_string(), a.decide_by.clone()),
        ("stix_test".to_string(), a.stix_test.clone()),
        ("stix_alpha".to_string(), a.stix_alpha.to_string()),
    ];
    for s in &sets {
        let people = s.counts.values().next().map_or(0, |c| c.0);
        counts.extend([
            (format!("stix_{}_role", s.name), if s.drops { "filter" } else { "report" }.to_string()),
            (format!("stix_{}_min_reads", s.name), s.min_reads.to_string()),
            (format!("stix_{}_people", s.name), people.to_string()),
            (format!("stix_{}_records_in_file", s.name), s.counts.len().to_string()),
            (format!("stix_{}_records_of_other_types", s.name), s.other_types.to_string()),
        ]);
    }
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
    fn facts_of_a_record() {
        let facts = |line: &str| record_facts(&Rec::parse(line).unwrap());
        assert_eq!(facts(&rec("")), ["DEL", "800", "symbolic"]);
        assert_eq!(facts("chr1\t100\tA\tACGTACGTACGTACGTACGT\tA\t.\tPASS\tSVTYPE=DEL"), ["DEL", "19", "written_out"]);
        assert_eq!(facts("chr1\t100\tB\tA\tA[chr2:500[\t.\tPASS\tSVTYPE=BND"), ["BND", ".", "breakend"]);
        // DRAGEN's incomplete insertion: no size
        assert_eq!(facts("chr1\t100\tC\tA\tACGTNNNNNACGT\t.\tPASS\tSVTYPE=INS"), ["INS", ".", "written_out"]);
        assert_eq!(facts("chr1\t100\tD\tA\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=300"), ["INS", "300", "symbolic"]);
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

    #[test]
    fn a_person_with_two_samples_counts_once_and_uncounted_people_do_not() {
        // P1 has two samples, P3 (sample C) is a relative that does not count
        let table = |rows: &[(&str, &str, bool)]| {
            People::new(rows.iter().map(|x| (x.0.to_string(), x.1.to_string(), x.2)).collect())
        };
        let people = Some(table(&[("A", "P1", true), ("A2", "P1", true), ("B", "P2", true), ("C", "P3", false)]).unwrap());
        let l = rec("STIX_ZERO=0;STIX_ONE=4;STIX_SAMPLE_DEPTH=A|6,A2|9,C|8,B|2");
        let r = Rec::parse(&l).unwrap();
        // samples A and A2 both have evidence: one person
        assert_eq!(people_counts(&r, 5, &people).unwrap(), Some((2, 1)));
        assert_eq!(people_counts(&r, 2, &people).unwrap(), Some((2, 2)));
        // no evidence at all
        let none = rec("STIX_ZERO=4;STIX_ONE=0");
        assert_eq!(people_counts(&Rec::parse(&none).unwrap(), 5, &people).unwrap(), Some((2, 0)));
        // the wrong table: another number of samples, or a sample it lacks
        let few = rec("STIX_ZERO=1;STIX_ONE=0");
        assert!(people_counts(&Rec::parse(&few).unwrap(), 5, &people).is_err());
        let other = rec("STIX_ZERO=3;STIX_ONE=1;STIX_SAMPLE_DEPTH=Z|9");
        assert!(people_counts(&Rec::parse(&other).unwrap(), 5, &people).is_err());
        // a sample listed twice
        assert!(table(&[("A", "P1", true), ("A", "P2", true)]).is_err());
        // without a table every sample is its own person
        assert_eq!(people_counts(&r, 5, &None).unwrap(), Some((4, 3)));
    }

    #[test]
    fn stix_sets_are_read_and_checked() {
        let dir = std::env::temp_dir().join(format!("stix_sets_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let at = |n: &str| dir.join(n).display().to_string();
        std::fs::write(at("long.vcf"), format!("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{}\n{}\n",
            rec("STIX_ZERO=1;STIX_ONE=1;STIX_SAMPLE_DEPTH=A|7"),
            rec("STIX_ZERO=2;STIX_ONE=0").replace("SVTYPE=DEL", "SVTYPE=INS"))).unwrap();
        std::fs::write(at("people.tsv"), "sample\tperson\tcounted\nA\tP1\tyes\nB\tP2\tno\n").unwrap();
        let head = "set\trole\tmin_reads\ttypes\tpeople\tvcf\n";
        std::fs::write(at("sets.tsv"), format!("{}long\treport\t5\tDEL,DUP\t{}\t{}\n", head, at("people.tsv"), at("long.vcf"))).unwrap();
        let sets = read_sets(&at("sets.tsv")).unwrap();
        assert_eq!((sets[0].name.as_str(), sets[0].drops, sets[0].other_types), ("long", false, 1));
        assert_eq!(sets[0].counts.get("SV1"), Some(&(1, 1)));
        // two sets that judge together: a person counted in both stops the run
        std::fs::write(at("short.vcf"), format!("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{}\n",
            rec("STIX_ZERO=1;STIX_ONE=1;STIX_SAMPLE_DEPTH=S1|4"))).unwrap();
        let both = |people: &str| {
            std::fs::write(at("short_people.tsv"), people).unwrap();
            std::fs::write(at("two.tsv"), format!("{}long\tfilter\t5\tDEL,DUP\t{}\t{}\nshort\tfilter\t3\tDEL\t{}\t{}\n", head,
                at("people.tsv"), at("long.vcf"), at("short_people.tsv"), at("short.vcf"))).unwrap();
            read_sets(&at("two.tsv"))
        };
        let e = both("sample\tperson\tcounted\nS1\tP1\tyes\nS2\tP9\tyes\n").err().unwrap();
        assert!(e.contains("P1 is counted in the STIX sets long and short"), "{}", e);
        let two = both("sample\tperson\tcounted\nS1\tP1\tno\nS2\tP9\tyes\n").unwrap();
        assert_eq!(two[1].counts.get("SV1"), Some(&(1, 0)));
        for bad in ["long\tkeep\t5\tDEL\t.\tx", "lo-ng\tfilter\t5\tDEL\t.\tx", "long\tfilter\tmany\tDEL\t.\tx"] {
            std::fs::write(at("bad.tsv"), format!("{}{}\n", head, bad)).unwrap();
            assert!(read_sets(&at("bad.tsv")).is_err(), "{}", bad);
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
