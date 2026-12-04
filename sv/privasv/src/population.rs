//! The population filter (population-filter): which records the population
//! databases call common, judged before STIX is asked (user, 23 November
//! 2026: "insert a nextflow task before the STIX annotation, to just remove
//! the gnomAD-SV or other database based high frequency (> 5%) variants
//! (annotated by NirVanna and AnnotSV) ... If an SV is considered > 5% by
//! any source, filter it out").
//!
//! Two inputs (user, 23 November 2026: "use the reader again to read from
//! JSON to retrieve the PAF from NirVanna. And read from upstream task
//! output to get AnnotSV PAF"):
//!   --annotsv          the AnnotSV step's map from record ID to its
//!                      frequency annotations (annotsv-collect
//!                      --frequencies-out)
//!   --nirvana-values   the table of
//!                        privasv nirvana-query --ids <kept IDs>
//!                          --fields NIRVANA_FIELDS (below)
//!                      one row per record; each source's cell is the JSON
//!                      Nirvana wrote for it, so counts are read from
//!                      Nirvana's own keys
//!
//! Sources, each optional (a record no source assessed stays):
//!   annotsv_benign         AnnotSV's benign layer: the highest frequency of
//!                          the benign entries of the record's type that
//!                          wholly contain it (B_<type>_AFmax; no counts)
//!   annotsv_gnomad_sv      the same-allele gnomAD-SV v4.1 site through
//!                          AnnotSV's user files (gnomad_sv_af, _ac, _an and
//!                          the highest group's _grpmax_af, _grpmax_an)
//!   nirvana_gnomad_genome  variants.gnomad        the record's own allele:
//!   nirvana_gnomad_exome   variants.gnomad-exome  allAf, allAc, allAn and
//!   nirvana_topmed         variants.topmed        <group>Af, <group>Ac,
//!   nirvana_onekg          variants.oneKg         <group>An; failedFilter
//!   nirvana_gnomad_sv      gnomad[]      entries Nirvana lists for a
//!   nirvana_onekg_sv       oneKg[]       symbolic record: the same keys,
//!   nirvana_gnomad_cnv     gnomad-cnv[]  allSf (share of people, no counts)
//!   nirvana_decipher       decipher[]    numDeletions or numDuplications
//!                                        of sampleSize people
//!
//! Which listed entry counts for a symbolic record follows AnnotSV's own
//! defaults (user: "If AnnotSV has a default settings of mutual overlap or
//! matching requirement, use that for NirVanna PAF annotations as well"),
//! read from AnnotSV 3.5's option list:
//!   -overlap 100         the entry covers the whole record
//!                        (--min-record-share 1.0)
//!   -reciprocal 0        the record need not cover the entry (--reciprocal)
//!   -minTotalNumber 500  at least 500 people tested (--min-alleles 1000)
//! and the entry has the record's type. The record's bases are pos+1 to end,
//! as Nirvana counts them; an insertion is one point, and an entry counts
//! when it holds that point (AnnotSV compares no insertion sizes either).
//!
//! A value counts when enough alleles were tested (--min-alleles; a source
//! that gives no number counts as it is: AnnotSV's benign layer, gnomAD CNV)
//! and its site passed the source's own filter (--use-failed-filter yes
//! counts the others too). A group's value counts beside that of all people
//! when the group is one of --groups (gnomAD's own choice for its highest
//! group: no founder groups) and has at least --min-group-an alleles.
//!
//! The test (user, 23 November 2026: "Any anno fields supporting PAF > 5%
//! variants can be filtered. Better we acquire the AC and AN directly, then
//! perform the binomial test"). With --test binomial (the default), a value
//! that comes with its count and number supports "above the limit" when the
//! chance of at least that count, were the true frequency exactly the limit,
//! is at most --alpha: PriVA's upper-tail test, with PriVA's BA1 settings
//! (limit 5%, alpha 0.01). A value without counts is compared with the
//! limit itself. Sources that count people, not alleles (DECIPHER), are
//! tested against the share of people who carry an allele of the limit's
//! frequency (1 - (1 - limit)^2, Hardy-Weinberg); a share of people without
//! counts (gnomAD CNV) is turned into an allele frequency the same way.
//! With --test value every value is compared with the limit itself.
//! A record is dropped when any source's counted value supports a frequency
//! above the limit.
use crate::evidence::type_match;
use crate::io::{create, field, put, put_str, read_lines, write_counts, Res, Tsv};
use crate::sv::upper;
use crate::text::{Tally, EMPTY};
use clap::Args as ClapArgs;
use serde_json::{Map, Value};
use std::collections::{HashMap, HashSet};
use std::io::Write;

pub const SOURCES: [&str; 10] = ["annotsv_benign", "annotsv_gnomad_sv", "nirvana_gnomad_genome",
    "nirvana_gnomad_exome", "nirvana_topmed", "nirvana_onekg", "nirvana_gnomad_sv", "nirvana_onekg_sv",
    "nirvana_gnomad_cnv", "nirvana_decipher"];
const N: usize = SOURCES.len();
/// The columns of --nirvana-values that hold a record's own allele, with
/// their source.
const BLOCKS: [(&str, usize); 4] = [("gnomad_genome", 2), ("gnomad_exome", 3), ("topmed", 4), ("onekg", 5)];
/// Its columns that hold the entries a source lists, with their source.
const LISTED: [(&str, usize); 4] = [("gnomad_sv", 6), ("onekg_sv", 7), ("gnomad_cnv", 8), ("decipher", 9)];
/// The --fields of the nirvana-query call that writes --nirvana-values:
/// column=path in the Nirvana JSON.
pub const NIRVANA_FIELDS: &str = "variant_id=id,pos=position,sv_end=svEnd,variant_end=variants.end,\
    variant_type=variants.variantType,gnomad_genome=variants.gnomad,gnomad_exome=variants.gnomad-exome,\
    topmed=variants.topmed,onekg=variants.oneKg,gnomad_sv=gnomad,onekg_sv=oneKg,gnomad_cnv=gnomad-cnv,\
    decipher=decipher";

#[derive(ClapArgs)]
pub struct Args {
    /// Records to judge, one ID per line (the family step's kept IDs)
    #[arg(long)]
    pub keep_ids: String,
    /// The AnnotSV step's frequency map (annotsv_benign_containing_af_max
    /// and gnomad_sv_* columns; either may be absent)
    #[arg(long)]
    pub annotsv: Option<String>,
    /// The table of nirvana-query with the columns of NIRVANA_FIELDS
    #[arg(long)]
    pub nirvana_values: Option<String>,
    /// The limit: a record is dropped when a counted value supports a
    /// frequency above it
    #[arg(long, default_value_t = 0.05)]
    pub max_af: f64,
    /// binomial: a value with count and number is tested (PriVA's upper-tail
    /// test); value: every value is compared with the limit itself
    #[arg(long, default_value = "binomial", value_parser = ["binomial", "value"])]
    pub test: String,
    /// The binomial test's level (PriVA's BA1: 0.01)
    #[arg(long, default_value_t = 0.01)]
    pub alpha: f64,
    /// A value of all people counts with at least this many alleles tested
    /// (AnnotSV's -minTotalNumber 500 people)
    #[arg(long, default_value_t = 1000)]
    pub min_alleles: u64,
    /// A group's value counts with at least this many alleles tested
    #[arg(long, default_value_t = 2000)]
    pub min_group_an: u64,
    /// The ancestry groups whose values count
    #[arg(long, default_value = "afr,amr,eas,eur,nfe,sas")]
    pub groups: String,
    /// Share of a symbolic record a listed entry must cover (AnnotSV's
    /// -overlap 100)
    #[arg(long, default_value_t = 1.0)]
    pub min_record_share: f64,
    /// yes: the record must cover that share of the entry too (AnnotSV's
    /// -reciprocal, off by default)
    #[arg(long, default_value = "no")]
    pub reciprocal: String,
    /// yes: values of sites that failed the source's own filter count too
    #[arg(long, default_value = "no")]
    pub use_failed_filter: String,
    /// The sources that may drop a record: all, or names joined by ','
    #[arg(long, default_value = "all")]
    pub sources: String,
    #[arg(long)]
    pub out_table: String,
    #[arg(long)]
    pub out_ids: String,
    #[arg(long)]
    pub counts: String,
}

struct Rule {
    max_af: f64,
    binomial: bool,
    alpha: f64,
    min_alleles: f64,
    min_group_an: f64,
    groups: HashSet<String>,
    min_record_share: f64,
    reciprocal: bool,
    use_failed: bool,
    on: [bool; N],
}

fn yes_or_no(name: &str, value: &str) -> Res<bool> {
    match value {
        "yes" => Ok(true),
        "no" => Ok(false),
        x => Err(format!("--{} must be yes or no, not '{}'", name, x)),
    }
}

impl Rule {
    fn new(a: &Args) -> Res<Rule> {
        let mut on = [a.sources == "all"; N];
        if a.sources != "all" {
            for name in a.sources.split(',') {
                let i = SOURCES.iter().position(|s| *s == name.trim())
                    .ok_or(format!("--sources: '{}' is not one of {}", name, SOURCES.join(", ")))?;
                on[i] = true;
            }
        }
        if !(a.max_af > 0.0 && a.max_af <= 1.0) || !(a.min_record_share > 0.0 && a.min_record_share <= 1.0) {
            return Err("--max-af and --min-record-share must be above 0 and at most 1".into());
        }
        if !(a.alpha > 0.0 && a.alpha < 1.0) {
            return Err("--alpha must be between 0 and 1".into());
        }
        Ok(Rule {
            max_af: a.max_af,
            binomial: a.test == "binomial",
            alpha: a.alpha,
            min_alleles: a.min_alleles as f64,
            min_group_an: a.min_group_an as f64,
            groups: a.groups.split(',').map(|g| g.trim().to_string()).filter(|g| !g.is_empty()).collect(),
            min_record_share: a.min_record_share,
            reciprocal: yes_or_no("reciprocal", &a.reciprocal)?,
            use_failed: yes_or_no("use-failed-filter", &a.use_failed_filter)?,
            on,
        })
    }

    /// Whether a value supports a frequency above the limit, and the
    /// test's chance when the value came with its count and number.
    fn common(&self, v: &Val) -> (bool, Option<f64>) {
        match v.counted {
            Some((k, n)) if self.binomial => {
                let limit = if v.people { people_share_of_allele_frequency(self.max_af) } else { self.max_af };
                let p = upper(k, n, limit);
                (k > 0 && p <= self.alpha, Some(p))
            }
            _ => (v.af > self.max_af, None),
        }
    }
}

fn num(s: &str) -> Option<f64> {
    if s.is_empty() || s == EMPTY { None } else { s.parse().ok().filter(|x: &f64| x.is_finite()) }
}

/// The allele frequency that gives this share of carriers among people
/// under Hardy-Weinberg: carriers = 1 - (1 - frequency)^2.
pub fn allele_frequency_of_people_share(share: f64) -> f64 {
    1.0 - (1.0 - share.clamp(0.0, 1.0)).sqrt()
}

/// The share of carriers among people at this allele frequency.
pub fn people_share_of_allele_frequency(frequency: f64) -> f64 {
    1.0 - (1.0 - frequency.clamp(0.0, 1.0)).powi(2)
}

/// One frequency value of a source, as an allele frequency, with the count
/// and number it came from when the source gives a number (`people`: they
/// count people, not alleles).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Val {
    af: f64,
    counted: Option<(u64, u64)>,
    people: bool,
}

/// A value that counts: a frequency with enough alleles tested (`least`;
/// people count double), or with no number when `number_needed` is off. A
/// number without a count gets PriVA's count: frequency times number,
/// rounded.
fn value(frequency: Option<f64>, number: Option<f64>, count: Option<f64>, least: f64, number_needed: bool,
    people: bool) -> Option<Val> {
    let f = frequency?;
    let scale = if people { 2.0 } else { 1.0 };
    match number {
        Some(n) if n * scale < least => return None,
        None if number_needed => return None,
        _ => {}
    }
    let counted = number.filter(|n| *n >= 1.0).map(|n| {
        let n = n as u64;
        let k = count.map_or((f * n as f64).round().max(0.0), |k| k.max(0.0)) as u64;
        (k.min(n), n)
    });
    Some(Val { af: if people { allele_frequency_of_people_share(f) } else { f }, counted, people })
}

/// What the sources say about one record, per source: the highest counted
/// frequency, whether a counted value supports "above the limit", the
/// smallest test chance, and the highest frequency of sites that failed
/// the source's filter.
#[derive(Clone, Default)]
struct Seen {
    used: [Option<f64>; N],
    common: [bool; N],
    p: [Option<f64>; N],
    failed: [Option<f64>; N],
}

impl Seen {
    fn add(&mut self, source: usize, value: Option<Val>, failed: bool, rule: &Rule) {
        let Some(v) = value else { return };
        if failed && !rule.use_failed {
            self.failed[source] = Some(self.failed[source].map_or(v.af, |b| b.max(v.af)));
            return;
        }
        self.used[source] = Some(self.used[source].map_or(v.af, |b| b.max(v.af)));
        let (common, p) = rule.common(&v);
        self.common[source] |= common;
        if let Some(p) = p {
            self.p[source] = Some(self.p[source].map_or(p, |b| b.min(p)));
        }
    }
}

/// loss or gain, for DECIPHER's two counts of a region.
fn direction(variant_type: &str) -> &'static str {
    match variant_type {
        "deletion" | "copy_number_loss" | "mobile_element_deletion" => "loss",
        "tandem_duplication" | "duplication" | "copy_number_gain" => "gain",
        _ => "",
    }
}

/// Whether a listed entry (begin to end) counts for a record (VCF position
/// and end), by the share of the record it covers.
fn holds(pos: i64, end: i64, begin: i64, entry_end: i64, entry_share: Option<f64>, rule: &Rule) -> bool {
    if end <= pos {
        // an insertion or another record without a span: one point, placed
        // on the anchor base or the base after it
        return begin <= pos + 1 && entry_end >= pos;
    }
    let (first, last) = (pos + 1, end);
    let covered = (last.min(entry_end) - first.max(begin) + 1).max(0) as f64;
    if covered / ((last - first + 1) as f64) + 1e-9 < rule.min_record_share {
        return false;
    }
    if rule.reciprocal {
        let share = entry_share.unwrap_or(covered / ((entry_end - begin + 1).max(1) as f64));
        if share + 1e-6 < rule.min_record_share {
            return false;
        }
    }
    true
}

fn optional<'r>(row: &'r [String], col: Option<usize>) -> &'r str {
    col.map_or(EMPTY, |i| field(row, i))
}

fn read_annotsv(path: &str, keep: &HashSet<&str>, rule: &Rule, seen: &mut HashMap<String, Seen>, counts: &mut Tally)
    -> Res<()> {
    let mut t = Tsv::open(path)?;
    let id = t.col("variant_id")?;
    let benign = t.opt_col("annotsv_benign_containing_af_max");
    let g: Vec<Option<usize>> = ["gnomad_sv_status", "gnomad_sv_af", "gnomad_sv_an", "gnomad_sv_ac",
        "gnomad_sv_grpmax_af", "gnomad_sv_grpmax_an"].iter().map(|n| t.opt_col(n)).collect();
    counts.add("annotsv_benign_column", benign.is_some() as u64);
    counts.add("annotsv_gnomad_sv_columns", g[0].is_some() as u64);
    while let Some(row) = t.row()? {
        let key = field(&row, id);
        if !keep.contains(key) {
            continue;
        }
        let s = seen.entry(key.to_string()).or_default();
        s.add(0, value(num(optional(&row, benign)), None, None, rule.min_alleles, false, false), false, rule);
        let status = optional(&row, g[0]);
        if status == "matched" || status == "matched_filtered_only" {
            let at = |i: usize| num(optional(&row, g[i]));
            let failed = status != "matched";
            s.add(1, value(at(1), at(2), at(3), rule.min_alleles, false, false), failed, rule);
            s.add(1, value(at(4), at(5), None, rule.min_group_an, true, false), failed, rule);
        }
    }
    Ok(())
}

/// The objects of a cell of --nirvana-values: one object, or a list of them.
fn objects(path: &str, column: &str, cell: &str) -> Res<Vec<Map<String, Value>>> {
    if cell == EMPTY || cell.is_empty() {
        return Ok(Vec::new());
    }
    let v: Value = serde_json::from_str(cell).map_err(|e| format!("{}: column {}: {}", path, column, e))?;
    Ok(match v {
        Value::Object(o) => vec![o],
        Value::Array(a) => a.into_iter().filter_map(|x| if let Value::Object(o) = x { Some(o) } else { None }).collect(),
        _ => Vec::new(),
    })
}

fn at(o: &Map<String, Value>, key: &str) -> Option<f64> {
    o.get(key).and_then(Value::as_f64).filter(|x| x.is_finite())
}

/// The values of one population block as Nirvana writes it: that of all
/// people (all<end>, with allAn and allAc) and those of the listed groups
/// (<group><end>, <group>An, <group>Ac). `end`: Af, or Sf for a share of
/// people.
fn block_values(o: &Map<String, Value>, end: &str, people: bool, rule: &Rule) -> Vec<Val> {
    let mut out = Vec::new();
    out.extend(value(at(o, &format!("all{}", end)), at(o, "allAn"), at(o, "allAc"), rule.min_alleles, false, people));
    for key in o.keys() {
        let Some(group) = key.strip_suffix(end).filter(|g| *g != "all" && rule.groups.contains(*g)) else { continue };
        out.extend(value(at(o, key), at(o, &format!("{}An", group)), at(o, &format!("{}Ac", group)),
            rule.min_group_an, true, people));
    }
    out
}

/// gnomAD's own allele of a record, as PriVA reads it for small variants
/// (gnomAD_joint_AF, _AN, _AF_max, _AN_max and the homozygote count): the
/// genome and the exome block of the record's own allele added together, as
/// gnomAD's joint values add its two callsets (privasv 0.27.0, 1 December
/// 2026; user: STIX first at 50 bases and over, gnomAD's exact-allele value
/// first below 50, "Yes, as proposed"). The class step reads it for
/// written-out records under 50 bases.
///   status    matched (a block whose site passed its filter),
///             matched_filtered_only (only failed sites; their values, as
///             gnomAD-SV's own status), no_match (Nirvana has the record
///             but no block), not_assessed (no Nirvana row; set by run)
///   af, an    the summed allele count over the summed allele number; a
///             site in one callset gets that callset's number only (the
///             other's alleles tested there are not in the JSON)
///   grpmax    the group of --groups with the highest summed frequency
///             (gnomAD's grpmax: no founder groups)
///   hom       allHc summed, when every counted block gives it
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OwnAllele {
    pub status: &'static str,
    pub af: Option<f64>,
    pub an: Option<f64>,
    pub grpmax_af: Option<f64>,
    pub grpmax_an: Option<f64>,
    pub hom: Option<f64>,
    pub callsets: Vec<&'static str>,
}

/// The table columns of `OwnAllele`.
pub const OWN_ALLELE_COLUMNS: [&str; 7] = ["gnomad_allele_status", "gnomad_allele_af", "gnomad_allele_an",
    "gnomad_allele_grpmax_af", "gnomad_allele_grpmax_an", "gnomad_allele_homozygotes", "gnomad_allele_callsets"];

pub fn own_allele(blocks: &[(&'static str, Map<String, Value>)], groups: &HashSet<String>) -> OwnAllele {
    if blocks.is_empty() {
        return OwnAllele { status: "no_match", ..Default::default() };
    }
    let failed = |o: &Map<String, Value>| o.get("failedFilter").and_then(Value::as_bool).unwrap_or(false);
    let passed: Vec<&(&'static str, Map<String, Value>)> = blocks.iter().filter(|(_, o)| !failed(o)).collect();
    let (status, used) = if passed.is_empty() { ("matched_filtered_only", blocks.iter().collect()) }
        else { ("matched", passed) };
    // count and number of one group of one block; a block without the count gets PriVA's
    let pair = |o: &Map<String, Value>, group: &str| -> Option<(f64, f64)> {
        let an = at(o, &format!("{}An", group))?;
        let ac = at(o, &format!("{}Ac", group)).or_else(|| at(o, &format!("{}Af", group)).map(|f| (f * an).round()))?;
        Some((ac, an))
    };
    let summed = |group: &str| -> Option<(f64, f64)> {
        used.iter().filter_map(|(_, o)| pair(o, group)).fold(None, |s, (c, n)| {
            let (a, b) = s.unwrap_or((0.0, 0.0));
            Some((a + c, b + n))
        })
    };
    let all = summed("all");
    let af = match all {
        Some((ac, an)) if an > 0.0 => Some(ac / an),
        _ => used.iter().find_map(|(_, o)| at(o, "allAf")),
    };
    let mut names: Vec<&String> = groups.iter().collect();
    names.sort();
    let mut best: Option<(f64, f64)> = None;
    for g in names {
        if let Some((ac, an)) = summed(g).filter(|(_, n)| *n > 0.0) {
            if best.is_none_or(|b| ac / an > b.0) {
                best = Some((ac / an, an));
            }
        }
    }
    OwnAllele {
        status,
        af,
        an: all.map(|x| x.1),
        grpmax_af: best.map(|b| b.0),
        grpmax_an: best.map(|b| b.1),
        hom: used.iter().map(|(_, o)| at(o, "allHc")).sum::<Option<f64>>(),
        callsets: used.iter().map(|(n, _)| *n).collect(),
    }
}

/// The cells of `OwnAllele` in the order of OWN_ALLELE_COLUMNS; values at
/// full precision (a count is recovered as frequency times number).
pub fn own_allele_cells(o: Option<&OwnAllele>) -> Vec<String> {
    let v = |x: Option<f64>| x.map_or(EMPTY.to_string(), |v| v.to_string());
    match o {
        None => std::iter::once("not_assessed".to_string()).chain(std::iter::repeat_n(EMPTY.to_string(), 6)).collect(),
        Some(o) => vec![o.status.to_string(), v(o.af), v(o.an), v(o.grpmax_af), v(o.grpmax_an), v(o.hom),
            if o.callsets.is_empty() { EMPTY.to_string() } else { o.callsets.join("+") }],
    }
}

fn read_nirvana(path: &str, keep: &HashSet<&str>, rule: &Rule, seen: &mut HashMap<String, Seen>,
    own: &mut HashMap<String, OwnAllele>, counts: &mut Tally) -> Res<()> {
    let mut t = Tsv::open(path)?;
    let c: Vec<usize> = ["variant_id", "pos", "sv_end", "variant_end", "variant_type"].iter().map(|n| t.col(n))
        .collect::<Res<Vec<_>>>().map_err(|e| format!("{} (write it with --fields {})", e, NIRVANA_FIELDS))?;
    let blocks: Vec<(usize, Option<usize>, &str)> = BLOCKS.iter().map(|(n, s)| (*s, t.opt_col(n), *n)).collect();
    let listed: Vec<(usize, Option<usize>, &str)> = LISTED.iter().map(|(n, s)| (*s, t.opt_col(n), *n)).collect();
    if blocks.iter().chain(&listed).all(|x| x.1.is_none()) {
        return Err(format!("{} has no source column (write it with --fields {})", path, NIRVANA_FIELDS));
    }
    while let Some(row) = t.row()? {
        let key = field(&row, c[0]);
        if !keep.contains(key) {
            continue;
        }
        counts.add("nirvana_records_read", 1);
        let s = seen.entry(key.to_string()).or_default();
        let mut gnomad: Vec<(&'static str, Map<String, Value>)> = Vec::new();
        for (source, col, name) in &blocks {
            for o in objects(path, name, optional(&row, *col))? {
                let failed = o.get("failedFilter").and_then(Value::as_bool).unwrap_or(false);
                for v in block_values(&o, "Af", false, rule) {
                    s.add(*source, Some(v), failed, rule);
                }
                match *source {
                    2 => gnomad.push(("genome", o)),
                    3 => gnomad.push(("exome", o)),
                    _ => {}
                }
            }
        }
        let mine = own_allele(&gnomad, &rule.groups);
        counts.add(format!("gnomad_allele:{}", mine.status), 1);
        own.insert(key.to_string(), mine);
        let whole = |i: usize| field(&row, c[i]).parse::<i64>().ok();
        let Some(pos) = whole(1) else { continue };
        let end = whole(2).or(whole(3)).unwrap_or(pos);
        let record_type = field(&row, c[4]);
        for (source, col, name) in &listed {
            for o in objects(path, name, optional(&row, *col))? {
                counts.add(format!("entries_read:{}", SOURCES[*source]), 1);
                let entry_type = o.get("variantType").and_then(Value::as_str).unwrap_or(EMPTY);
                let fit = type_match(name, record_type, entry_type);
                if !(fit == "same" || fit == "either_direction" || (*source == 9 && fit == "no_type")) {
                    counts.add(format!("entries_of_other_type:{}", SOURCES[*source]), 1);
                    continue;
                }
                let place = |k: &str| o.get(k).and_then(Value::as_i64);
                let (Some(begin), Some(entry_end)) = (place("begin"), place("end")) else {
                    counts.add(format!("entries_without_a_place:{}", SOURCES[*source]), 1);
                    continue;
                };
                if !holds(pos, end, begin, entry_end, at(&o, "annotationOverlap"), rule) {
                    counts.add(format!("entries_not_covering_the_record:{}", SOURCES[*source]), 1);
                    continue;
                }
                counts.add(format!("entries_counted:{}", SOURCES[*source]), 1);
                let failed = o.get("failedFilter").and_then(Value::as_bool).unwrap_or(false);
                let values = match *source {
                    // a share of people, no counts
                    8 => block_values(&o, "Sf", true, rule),
                    // DECIPHER: people with a deletion, or with a duplication, of the region
                    9 => {
                        let (f, k) = match direction(record_type) {
                            "loss" => ("deletionFrequency", "numDeletions"),
                            "gain" => ("duplicationFrequency", "numDuplications"),
                            _ => continue,
                        };
                        value(at(&o, f), at(&o, "sampleSize"), at(&o, k), rule.min_alleles, false, true)
                            .into_iter().collect()
                    }
                    _ => block_values(&o, "Af", false, rule),
                };
                for v in values {
                    s.add(*source, Some(v), failed, rule);
                }
            }
        }
    }
    Ok(())
}

pub const COLUMNS: [&str; 5] = ["variant_id", "population_verdict", "population_basis", "population_max_af",
    "population_max_source"];

fn four(x: Option<f64>) -> String {
    x.map_or(EMPTY.to_string(), |v| format!("{:.6}", v))
}

fn top(values: &[Option<f64>; N], rule: &Rule, lowest: bool) -> Option<(f64, usize)> {
    (0..N).filter(|i| rule.on[*i]).filter_map(|i| values[i].map(|v| (v, i)))
        .fold(None, |best: Option<(f64, usize)>, x| {
            if best.map_or(true, |b| if lowest { x.0 < b.0 } else { x.0 > b.0 }) { Some(x) } else { best }
        })
}

pub fn run(a: Args) -> Res<()> {
    let rule = Rule::new(&a)?;
    let mut order: Vec<String> = Vec::new();
    let mut known_ids: HashSet<String> = HashSet::new();
    for line in read_lines(&a.keep_ids)? {
        let id = line.trim();
        if !id.is_empty() && !id.starts_with('#') && known_ids.insert(id.to_string()) {
            order.push(id.to_string());
        }
    }
    let keep: HashSet<&str> = order.iter().map(String::as_str).collect();
    let mut seen: HashMap<String, Seen> = HashMap::new();
    let mut own: HashMap<String, OwnAllele> = HashMap::new();
    let mut counts = Tally::default();
    if let Some(p) = &a.annotsv {
        read_annotsv(p, &keep, &rule, &mut seen, &mut counts)?;
    }
    if let Some(p) = &a.nirvana_values {
        read_nirvana(p, &keep, &rule, &mut seen, &mut own, &mut counts)?;
    }
    let mut out = create(&a.out_table)?;
    let source_columns: Vec<String> = SOURCES.iter().map(|s| format!("paf_{}", s)).collect();
    let header: Vec<&str> = COLUMNS.iter().copied().chain(source_columns.iter().map(String::as_str))
        .chain(["population_failed_filter_max_af", "population_failed_filter_source", "population_test",
            "population_min_p", "population_min_p_source"]).chain(OWN_ALLELE_COLUMNS).collect();
    put_str(&mut out, &header)?;
    let mut ids = create(&a.out_ids)?;
    let nothing = Seen::default();
    for id in &order {
        let s = seen.get(id).unwrap_or(&nothing);
        let above: Vec<&str> = (0..N).filter(|i| rule.on[*i] && s.common[*i]).map(|i| SOURCES[i]).collect();
        let assessed: Vec<&str> = (0..N).filter(|i| rule.on[*i] && s.used[*i].is_some()).map(|i| SOURCES[i]).collect();
        let highest = top(&s.used, &rule, false);
        let top_failed = top(&s.failed, &rule, false);
        let least_p = top(&s.p, &rule, true);
        let dropped = !above.is_empty();
        let basis = if dropped {
            format!("common_in:{}", above.join("+"))
        } else if assessed.is_empty() {
            "no_source".to_string()
        } else {
            format!("assessed_by:{}", assessed.join("+"))
        };
        counts.add("records_judged", 1);
        counts.add(if dropped { "dropped" } else { "kept" }, 1);
        counts.add(format!("{}:{}", if dropped { "dropped" } else { "kept" }, basis), 1);
        for name in &assessed {
            counts.add(format!("assessed:{}", name), 1);
        }
        for name in &above {
            counts.add(format!("above_limit:{}", name), 1);
        }
        if above.len() == 1 {
            counts.add(format!("above_limit_in_this_source_only:{}", above[0]), 1);
        }
        if !dropped && highest.map_or(false, |x| x.0 > rule.max_af) {
            counts.add("kept_though_a_value_is_above_the_limit_without_the_test_supporting_it", 1);
        }
        if !dropped && top_failed.map_or(false, |x| x.0 > rule.max_af) {
            counts.add("kept_though_above_limit_at_a_site_that_failed_its_filter", 1);
        }
        if !dropped {
            writeln!(ids, "{}", id).map_err(|e| e.to_string())?;
        }
        let mut row = vec![id.clone(), if dropped { "dropped" } else { "kept" }.to_string(), basis,
            four(highest.map(|x| x.0)), highest.map_or(EMPTY.to_string(), |x| SOURCES[x.1].to_string())];
        row.extend((0..N).map(|i| four(s.used[i])));
        row.extend([four(top_failed.map(|x| x.0)), top_failed.map_or(EMPTY.to_string(), |x| SOURCES[x.1].to_string()),
            a.test.clone(), least_p.map_or(EMPTY.to_string(), |x| format!("{:.4e}", x.0)),
            least_p.map_or(EMPTY.to_string(), |x| SOURCES[x.1].to_string())]);
        row.extend(own_allele_cells(own.get(id)));
        put(&mut out, &row)?;
    }
    out.flush().map_err(|e| e.to_string())?;
    ids.flush().map_err(|e| e.to_string())?;
    let mut rows = vec![
        ("max_af".to_string(), a.max_af.to_string()),
        ("test".to_string(), a.test.clone()),
        ("alpha".to_string(), a.alpha.to_string()),
        ("min_alleles".to_string(), a.min_alleles.to_string()),
        ("min_group_an".to_string(), a.min_group_an.to_string()),
        ("groups".to_string(), a.groups.clone()),
        ("min_record_share".to_string(), a.min_record_share.to_string()),
        ("reciprocal".to_string(), a.reciprocal.clone()),
        ("use_failed_filter".to_string(), a.use_failed_filter.clone()),
        ("sources".to_string(), a.sources.clone()),
        ("annotsv_table_given".to_string(), if a.annotsv.is_some() { "yes" } else { "no" }.to_string()),
        ("nirvana_values_given".to_string(), if a.nirvana_values.is_some() { "yes" } else { "no" }.to_string()),
    ];
    for key in ["records_judged", "kept", "dropped"] {
        if !counts.0.contains_key(key) {
            counts.add(key, 0);
        }
    }
    rows.extend(counts.rows());
    write_counts(&a.counts, &rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn rule() -> Rule {
        Rule { max_af: 0.05, binomial: true, alpha: 0.01, min_alleles: 1000.0, min_group_an: 2000.0,
            groups: ["afr", "amr", "eas", "eur", "nfe", "sas"].iter().map(|g| g.to_string()).collect(),
            min_record_share: 1.0, reciprocal: false, use_failed: false, on: [true; N] }
    }

    #[test]
    fn people_and_alleles() {
        // 9.75% of people carry an allele of 5%
        assert!((allele_frequency_of_people_share(0.0975) - 0.05).abs() < 1e-9);
        assert!((people_share_of_allele_frequency(0.05) - 0.0975).abs() < 1e-12);
        assert_eq!(allele_frequency_of_people_share(0.0), 0.0);
        assert_eq!(allele_frequency_of_people_share(1.0), 1.0);
    }

    #[test]
    fn which_values_count_and_what_the_test_says() {
        let r = rule();
        let alleles = |f: f64, n: Option<f64>, k: Option<f64>| value(Some(f), n, k, 1000.0, false, false);
        // enough alleles: the count is Nirvana's, or frequency times number
        assert_eq!(alleles(0.02, Some(5008.0), Some(101.0)).unwrap().counted, Some((101, 5008)));
        assert_eq!(alleles(0.02, Some(5008.0), None).unwrap().counted, Some((100, 5008)));
        // too few alleles tested
        assert_eq!(alleles(0.5, Some(40.0), None), None);
        // no number given: counts as it is, compared with the limit itself
        let bare = alleles(0.3, None, None).unwrap();
        assert_eq!((bare.counted, r.common(&bare)), (None, (true, None)));
        // a group needs its number
        assert_eq!(value(Some(0.5), None, None, 2000.0, true, false), None);
        // 105 of 2012 alleles is 5.2%, but not more than chance allows at 5%
        let near = value(Some(0.0522), Some(2012.0), Some(105.0), 2000.0, true, false).unwrap();
        let (common, p) = r.common(&near);
        assert!(!common && p.unwrap() > 0.2 && p.unwrap() < 0.5, "{:?}", p);
        // 1,800 of 30,000 is 6%: far beyond chance
        let clear = value(Some(0.06), Some(30000.0), None, 2000.0, true, false).unwrap();
        assert!(r.common(&clear).0 && r.common(&clear).1.unwrap() < 1e-10);
        // people: the number doubles for the least number, the frequency
        // becomes an allele frequency, the test is against 9.75% of people
        assert_eq!(value(Some(0.0975), Some(400.0), None, 1000.0, false, true), None);
        let people = value(Some(0.2), Some(500.0), Some(100.0), 1000.0, false, true).unwrap();
        assert!((people.af - 0.105573).abs() < 1e-6 && people.counted == Some((100, 500)) && r.common(&people).0);
        let few = value(Some(0.1), Some(500.0), Some(50.0), 1000.0, false, true).unwrap();
        assert!(!r.common(&few).0, "50 of 500 people is 10%, the limit is 9.75% of people");
        // without the test every value is compared with the limit
        let mut plain = rule();
        plain.binomial = false;
        assert!(plain.common(&near).0 && plain.common(&near).1.is_none());
    }

    #[test]
    fn blocks_as_nirvana_writes_them() {
        let r = rule();
        let o: Map<String, Value> = serde_json::from_str(r#"{"allAf":0.02,"allAn":150000,"allAc":3000,
            "afrAf":0.08,"afrAn":30000,"afrAc":2400,"asjAf":0.4,"asjAn":3000,"asjAc":1200,
            "easAf":0.9,"easAn":100,"easAc":90,"midAf":0.5,"allHc":3}"#).unwrap();
        let v = block_values(&o, "Af", false, &r);
        // all people and afr; the founder group, the small group and the group without a number do not count
        assert_eq!(v.len(), 2);
        assert!(v.contains(&Val { af: 0.02, counted: Some((3000, 150000)), people: false }));
        assert!(v.contains(&Val { af: 0.08, counted: Some((2400, 30000)), people: false }));
        let cnv: Map<String, Value> = serde_json::from_str(r#"{"allSf":0.12,"afrSf":0.5}"#).unwrap();
        let v = block_values(&cnv, "Sf", true, &r);
        assert!(v.len() == 1 && v[0].counted.is_none() && (v[0].af - 0.061917).abs() < 1e-6);
    }

    #[test]
    fn own_allele_adds_genome_and_exome() {
        let r = rule();
        let block = |s: &str| -> Map<String, Value> { serde_json::from_str(s).unwrap() };
        let genome = block(r#"{"allAf":0.001,"allAn":150000,"allAc":150,"allHc":1,
            "nfeAf":0.002,"nfeAn":60000,"nfeAc":120,"finAf":0.3,"finAn":10000,"finAc":3000}"#);
        let exome = block(r#"{"allAf":0.0005,"allAn":1000000,"allAc":500,"allHc":2,
            "nfeAf":0.0008,"nfeAn":500000,"nfeAc":400,"afrAf":0.004,"afrAn":20000,"afrAc":80}"#);
        let o = own_allele(&[("genome", genome.clone()), ("exome", exome.clone())], &r.groups);
        assert_eq!(o.status, "matched");
        assert_eq!((o.an, o.hom, o.callsets.clone()), (Some(1150000.0), Some(3.0), vec!["genome", "exome"]));
        assert!((o.af.unwrap() - 650.0 / 1150000.0).abs() < 1e-15);
        // the highest summed group: afr 80/20000 (the founder group fin does not count)
        assert_eq!((o.grpmax_af, o.grpmax_an), (Some(0.004), Some(20000.0)));
        // a failed site counts only when no site passed
        let mut failed = exome.clone();
        failed.insert("failedFilter".into(), Value::Bool(true));
        let o = own_allele(&[("genome", genome.clone()), ("exome", failed.clone())], &r.groups);
        assert_eq!((o.status, o.an), ("matched", Some(150000.0)));
        assert_eq!(own_allele(&[("exome", failed)], &r.groups).status, "matched_filtered_only");
        // a block without the homozygote count: unknown; no block: no_match
        let mut no_hc = genome;
        no_hc.remove("allHc");
        assert_eq!(own_allele(&[("genome", no_hc), ("exome", exome)], &r.groups).hom, None);
        assert_eq!(own_allele(&[], &r.groups).status, "no_match");
        assert_eq!(own_allele_cells(None)[0], "not_assessed");
    }

    #[test]
    fn which_entry_holds_a_record() {
        let mut r = rule();
        // the record's bases are 1001 to 2000
        assert!(holds(1000, 2000, 1001, 2000, Some(1.0), &r));
        assert!(holds(1000, 2000, 1, 900000, Some(0.001), &r));
        // one base of the record is outside
        assert!(!holds(1000, 2000, 1002, 2000, None, &r));
        assert!(!holds(1000, 2000, 900, 1999, None, &r));
        // an insertion is a point
        assert!(holds(1000, 1000, 1000, 1001, None, &r));
        assert!(holds(1000, 1000, 1001, 1400, None, &r));
        assert!(!holds(1000, 1000, 1002, 1400, None, &r));
        // with the record's share lowered, and with the entry's share asked too
        r.min_record_share = 0.8;
        assert!(holds(1000, 2000, 1101, 2000, None, &r));
        assert!(!holds(1000, 2000, 1301, 2000, None, &r));
        r.reciprocal = true;
        assert!(!holds(1000, 2000, 1, 900000, Some(0.001), &r));
        assert!(holds(1000, 2000, 1001, 2100, Some(0.909), &r));
        // no share from Nirvana: from the places
        assert!(holds(1000, 2000, 1001, 2100, None, &r));
        assert!(!holds(1000, 2000, 1001, 5000, None, &r));
    }

    fn file(dir: &std::path::Path, name: &str, text: &str) -> String {
        let p = dir.join(name);
        fs::write(&p, text).unwrap();
        p.display().to_string()
    }

    #[test]
    fn records_are_dropped_by_any_source_that_supports_the_limit() {
        let dir = std::env::temp_dir().join(format!("population_filter_test_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let ids = file(&dir, "ids.txt", "A\nB\nC\nD\nE\nF\nG\nH\nI\nJ\n");
        // A: benign layer 10%; B: gnomAD-SV site 2% with a group of 6%;
        // C: only a site gnomAD filtered; D: benign layer exactly 5% (not above)
        let annotsv = file(&dir, "annotsv.tsv", "variant_id\tannotsv_benign_containing_af_max\tgnomad_sv_status\t\
            gnomad_sv_af\tgnomad_sv_ac\tgnomad_sv_an\tgnomad_sv_grpmax_af\tgnomad_sv_grpmax_an\n\
            A\t0.1\tno_match\t.\t.\t.\t.\t.\n\
            B\t.\tmatched\t0.02\t2400\t120000\t0.06\t30000\n\
            C\t.\tmatched_filtered_only\t0.4\t48000\t120000\t0.5\t30000\n\
            D\t0.05\tno_match\t.\t.\t.\t.\t.\n\
            Z\t0.9\tno_match\t.\t.\t.\t.\t.\n");
        // E: its own allele at 7% in gnomAD genomes; F: 30% but the sites failed their filters;
        // G: a 1000 Genomes group far above the limit; J: a group at 5.2% of 2,012 alleles,
        // above the limit but within chance;
        // H: a deletion wholly inside a common gnomAD-SV deletion (and a common
        // duplication, another type, and a common deletion that covers half of it);
        // I: a loss inside a gnomAD CNV entry carried by 12% of people (DECIPHER's 40 people are too few)
        let head = "variant_id\tpos\tsv_end\tvariant_end\tvariant_type\tgnomad_genome\tgnomad_exome\ttopmed\tonekg\t\
            gnomad_sv\tonekg_sv\tgnomad_cnv\tdecipher\n";
        let nirvana = file(&dir, "nirvana.tsv", &format!("{}{}", head, [
            r#"E	100	.	120	deletion	{"allAf":0.07,"allAn":150000,"allAc":10500,"afrAf":0.01,"afrAn":40000,"afrAc":400}	.	.	.	.	.	.	."#,
            r#"F	200	.	230	deletion	{"allAf":0.3,"allAn":150000,"allAc":45000,"failedFilter":true}	.	{"allAf":0.3,"allAn":120000,"allAc":36000,"failedFilter":true}	.	.	.	.	."#,
            r#"G	300	.	300	insertion	.	.	.	{"allAf":0.01,"allAn":5008,"allAc":50,"eurAf":0.2,"eurAn":2012,"eurAc":402}	.	.	.	."#,
            r#"J	400	.	400	insertion	.	.	.	{"allAf":0.01,"allAn":5008,"allAc":50,"eurAf":0.0522,"eurAn":2012,"eurAc":105}	.	.	.	."#,
            r#"H	1000	2000	2000	deletion	.	.	.	.	[{"variantId":"BIG_DEL","variantType":"deletion","begin":1,"end":100000,"allAf":0.2,"allAn":120000,"allAc":24000,"annotationOverlap":0.01},{"variantId":"BIG_DUP","variantType":"duplication","begin":1,"end":100000,"allAf":0.9,"allAn":120000,"allAc":108000},{"variantId":"HALF_DEL","variantType":"deletion","begin":1501,"end":2000,"allAf":0.9,"allAn":120000,"allAc":108000}]	.	.	."#,
            r#"I	5000	6000	6000	copy_number_loss	.	.	.	.	.	.	[{"variantId":"CNV1","variantType":"copy_number_loss","begin":4900,"end":6100,"allSf":0.12}]	[{"begin":4000,"end":7000,"sampleSize":40,"numDeletions":36,"deletionFrequency":0.9,"numDuplications":20,"duplicationFrequency":0.5}]"#,
            r#"Z	5000	6000	6000	copy_number_loss	.	.	.	.	.	.	[{"variantType":"copy_number_loss","begin":4900,"end":6100,"allSf":0.12}]	."#,
        ].join("\n") + "\n"));
        let at = |n: &str| dir.join(n).display().to_string();
        let args = |sources: &str, reciprocal: &str, test: &str| Args {
            keep_ids: ids.clone(), annotsv: Some(annotsv.clone()), nirvana_values: Some(nirvana.clone()), max_af: 0.05,
            test: test.into(), alpha: 0.01, min_alleles: 1000, min_group_an: 2000,
            groups: "afr,amr,eas,eur,nfe,sas".into(), min_record_share: 1.0, reciprocal: reciprocal.into(),
            use_failed_filter: "no".into(), sources: sources.into(), out_table: at("out.tsv"),
            out_ids: at("ids_out.txt"), counts: at("counts.tsv") };
        run(args("all", "no", "binomial")).unwrap();
        let kept = fs::read_to_string(at("ids_out.txt")).unwrap();
        assert_eq!(kept, "C\nD\nF\nJ\n", "{}", kept);
        let table = fs::read_to_string(at("out.tsv")).unwrap();
        let row = |id: &str| table.lines().find(|l| l.starts_with(&format!("{}\t", id))).unwrap().to_string();
        assert!(row("A").contains("\tdropped\tcommon_in:annotsv_benign\t0.100000\tannotsv_benign\t"), "{}", row("A"));
        assert!(row("B").contains("common_in:annotsv_gnomad_sv\t0.060000"), "{}", row("B"));
        assert!(row("C").contains("\tkept\tno_source\t.\t.\t") && row("C").contains("0.500000\tannotsv_gnomad_sv\tbinomial"),
            "{}", row("C"));
        assert!(row("D").contains("\tkept\tassessed_by:annotsv_benign\t0.050000"), "{}", row("D"));
        assert!(row("E").contains("common_in:nirvana_gnomad_genome\t0.070000"), "{}", row("E"));
        assert!(row("F").contains("\tkept\tno_source\t"), "{}", row("F"));
        assert!(row("G").contains("common_in:nirvana_onekg\t0.200000"), "{}", row("G"));
        // the wholly containing deletion counts; the duplication and the half-covering deletion do not
        assert!(row("H").contains("common_in:nirvana_gnomad_sv\t0.200000"), "{}", row("H"));
        // 12% of people is an allele frequency of 6.2%
        assert!(row("I").contains("common_in:nirvana_gnomad_cnv\t0.061917"), "{}", row("I"));
        // above the limit, kept by the test, with the test's chance in the table
        assert!(row("J").contains("\tkept\tassessed_by:nirvana_onekg\t0.052200\tnirvana_onekg\t"), "{}", row("J"));
        assert!(row("J").contains("\tnirvana_onekg\tno_match\t.\t.\t.\t.\t.\t.") && row("J").contains("\tbinomial\t3."),
            "{}", row("J"));
        // gnomAD's own allele: the genome block alone (no homozygote count given);
        // F: a failed genome site (its TOPMed site is not gnomAD's); A has no Nirvana row
        assert!(row("E").ends_with("\tmatched\t0.07\t150000\t0.01\t40000\t.\tgenome"), "{}", row("E"));
        assert!(row("F").ends_with("\tmatched_filtered_only\t0.3\t150000\t.\t.\t.\tgenome"), "{}", row("F"));
        assert!(row("A").ends_with("\tnot_assessed\t.\t.\t.\t.\t.\t."), "{}", row("A"));
        assert!(!table.contains("\nZ\t"));
        let c = fs::read_to_string(at("counts.tsv")).unwrap();
        for line in ["records_judged\t10", "kept\t4", "dropped\t6", "above_limit:nirvana_gnomad_sv\t1",
            "kept_though_above_limit_at_a_site_that_failed_its_filter\t2", "entries_of_other_type:nirvana_gnomad_sv\t1",
            "entries_not_covering_the_record:nirvana_gnomad_sv\t1", "entries_counted:nirvana_decipher\t1",
            "kept_though_a_value_is_above_the_limit_without_the_test_supporting_it\t1", "test\tbinomial", "alpha\t0.01"] {
            assert!(c.lines().any(|l| l == line), "{} not in\n{}", line, c);
        }
        // without the test J is dropped as well
        run(args("all", "no", "value")).unwrap();
        assert_eq!(fs::read_to_string(at("ids_out.txt")).unwrap(), "C\nD\nF\n");
        // with a mutual share asked, the big deletion no longer counts for H
        run(args("all", "yes", "binomial")).unwrap();
        assert!(fs::read_to_string(at("ids_out.txt")).unwrap().contains("H\n"));
        // only the named sources drop
        run(args("annotsv_benign", "no", "binomial")).unwrap();
        assert_eq!(fs::read_to_string(at("ids_out.txt")).unwrap(), "B\nC\nD\nE\nF\nG\nH\nI\nJ\n");
        assert!(run(args("gnomad", "no", "binomial")).is_err());
        assert!(run(args("all", "maybe", "binomial")).is_err());
        fs::remove_dir_all(&dir).unwrap();
    }
}
