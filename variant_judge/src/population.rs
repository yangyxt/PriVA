//! The population filter (population-filter): which records the population
//! databases call common, judged before STIX is asked (user, 23 November
//! 2026: "insert a nextflow task before the STIX annotation, to just remove
//! the gnomAD-SV or other database based high frequency (> 5%) variants
//! (annotated by NirVanna and AnnotSV) ... If an SV is considered > 5% by
//! any source, filter it out").
//!
//! Sources, each optional (a record no source assessed stays):
//!   annotsv_benign         AnnotSV's benign layer: the highest frequency of
//!                          the benign entries of the record's type that
//!                          wholly contain it (B_<type>_AFmax)
//!   annotsv_gnomad_sv      the same-allele gnomAD-SV v4.1 site through
//!                          AnnotSV's user files (gnomad_sv_* columns)
//!   nirvana_gnomad_genome, nirvana_gnomad_exome, nirvana_topmed,
//!   nirvana_onekg          Nirvana's values of the record's own allele
//!                          (records with written-out alleles)
//!   nirvana_gnomad_sv, nirvana_onekg_sv, nirvana_gnomad_cnv,
//!   nirvana_decipher       the entries Nirvana lists for a symbolic record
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
//! The Nirvana reader must keep every listed entry for this
//! (--evidence_links all): with its default it keeps only entries of a
//! mutual overlap of one half or more, so a larger containing entry is not
//! in its tables, and fewer records are dropped.
//!
//! A value counts when enough alleles were tested (--min-alleles; a source
//! that gives no number counts as it is: AnnotSV's benign layer, gnomAD CNV)
//! and its site passed the source's own filter (--use-failed-filter yes
//! counts the others too). The highest ancestry-group frequency counts
//! beside the frequency of all people when the group is one of --groups
//! (gnomAD's own choice for its highest group: no founder groups) and has
//! at least --min-group-an alleles. Sources that count people, not alleles
//! (gnomAD CNV, DECIPHER), are turned into an allele frequency as
//! 1 - sqrt(1 - share of people), the Hardy-Weinberg relation.
//! A record is dropped when any source's counted value is above --max-af.
use crate::io::{create, field, put, put_str, read_lines, write_counts, Res, Tsv};
use crate::text::{Tally, EMPTY};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

pub const SOURCES: [&str; 10] = ["annotsv_benign", "annotsv_gnomad_sv", "nirvana_gnomad_genome",
    "nirvana_gnomad_exome", "nirvana_topmed", "nirvana_onekg", "nirvana_gnomad_sv", "nirvana_onekg_sv",
    "nirvana_gnomad_cnv", "nirvana_decipher"];
const N: usize = SOURCES.len();
/// The reader's block names of a record's own allele, with their source.
const BLOCKS: [(&str, usize); 4] = [("gnomad_genome", 2), ("gnomad_exome", 3), ("topmed", 4), ("onekg", 5)];
/// The reader's names of the sources that list entries, with their source.
const LISTED: [(&str, usize); 4] = [("gnomad_sv", 6), ("onekg_sv", 7), ("gnomad_cnv", 8), ("decipher", 9)];

#[derive(ClapArgs)]
pub struct Args {
    /// Records to judge, one ID per line (the family step's kept IDs)
    #[arg(long)]
    pub keep_ids: String,
    /// Collected AnnotSV table (annotsv_benign_containing_af_max and
    /// gnomad_sv_* columns; either may be absent)
    #[arg(long)]
    pub annotsv: Option<String>,
    /// The Nirvana reader's evidence table (one row per record)
    #[arg(long)]
    pub evidence: Option<String>,
    /// The Nirvana reader's evidence links (needs --entries)
    #[arg(long)]
    pub links: Option<String>,
    /// The Nirvana reader's evidence entries
    #[arg(long)]
    pub entries: Option<String>,
    /// Drop a record when a counted value is above this
    #[arg(long, default_value_t = 0.05)]
    pub max_af: f64,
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
        Ok(Rule {
            max_af: a.max_af,
            min_alleles: a.min_alleles as f64,
            min_group_an: a.min_group_an as f64,
            groups: a.groups.split(',').map(|g| g.trim().to_string()).filter(|g| !g.is_empty()).collect(),
            min_record_share: a.min_record_share,
            reciprocal: yes_or_no("reciprocal", &a.reciprocal)?,
            use_failed: yes_or_no("use-failed-filter", &a.use_failed_filter)?,
            on,
        })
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

/// The highest value of one population block that counts: that of all
/// people (enough alleles tested, or no number given) and those of the
/// listed groups (each with enough alleles). `people`: the block counts
/// people, so numbers double and frequencies become allele frequencies.
fn block_value(af: &str, an: &str, groups: &str, people: bool, rule: &Rule) -> Option<f64> {
    let scale = if people { 2.0 } else { 1.0 };
    let turn = |f: f64| if people { allele_frequency_of_people_share(f) } else { f };
    let mut best: Option<f64> = None;
    if let Some(f) = num(af) {
        if num(an).map_or(true, |n| n * scale >= rule.min_alleles) {
            best = Some(turn(f));
        }
    }
    for item in groups.split(';') {
        let Some((group, values)) = item.split_once('=') else { continue };
        if !rule.groups.contains(group) {
            continue;
        }
        let mut parts = values.split('/');
        if let (Some(f), Some(n)) = (parts.next().and_then(num), parts.next().and_then(num)) {
            if n * scale >= rule.min_group_an {
                best = Some(best.map_or(turn(f), |b| b.max(turn(f))));
            }
        }
    }
    best
}

/// What the sources say about one record: per source the highest counted
/// value, and the highest value of sites that failed the source's filter.
#[derive(Clone, Default)]
struct Seen {
    used: [Option<f64>; N],
    failed: [Option<f64>; N],
}

impl Seen {
    fn add(&mut self, source: usize, value: Option<f64>, failed: bool, rule: &Rule) {
        let Some(v) = value else { return };
        let slot = if failed && !rule.use_failed { &mut self.failed[source] } else { &mut self.used[source] };
        *slot = Some(slot.map_or(v, |b| b.max(v)));
    }
}

/// loss or gain, for DECIPHER's two frequencies of a region.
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

struct Link {
    id: String,
    pos: i64,
    end: i64,
    variant_type: String,
    source: usize,
    entry: String,
    entry_share: Option<f64>,
}

fn optional<'r>(row: &'r [String], col: Option<usize>) -> &'r str {
    col.map_or(EMPTY, |i| field(row, i))
}

fn read_annotsv(path: &str, keep: &HashSet<&str>, rule: &Rule, seen: &mut HashMap<String, Seen>, counts: &mut Tally)
    -> Res<()> {
    let mut t = Tsv::open(path)?;
    let id = t.col("variant_id")?;
    let benign = t.opt_col("annotsv_benign_containing_af_max");
    let g: Vec<Option<usize>> = ["gnomad_sv_status", "gnomad_sv_af", "gnomad_sv_an", "gnomad_sv_grpmax_af",
        "gnomad_sv_grpmax_an"].iter().map(|n| t.opt_col(n)).collect();
    counts.add("annotsv_benign_column", benign.is_some() as u64);
    counts.add("annotsv_gnomad_sv_columns", g[0].is_some() as u64);
    while let Some(row) = t.row()? {
        let key = field(&row, id);
        if !keep.contains(key) {
            continue;
        }
        let s = seen.entry(key.to_string()).or_default();
        s.add(0, num(optional(&row, benign)), false, rule);
        let status = optional(&row, g[0]);
        if status == "matched" || status == "matched_filtered_only" {
            let all = num(optional(&row, g[1]))
                .filter(|_| num(optional(&row, g[2])).map_or(true, |n| n >= rule.min_alleles));
            let group = num(optional(&row, g[3]))
                .filter(|_| num(optional(&row, g[4])).map_or(false, |n| n >= rule.min_group_an));
            let value = match (all, group) { (Some(x), Some(y)) => Some(x.max(y)), (x, y) => x.or(y) };
            s.add(1, value, status != "matched", rule);
        }
    }
    Ok(())
}

fn read_evidence(path: &str, keep: &HashSet<&str>, rule: &Rule, seen: &mut HashMap<String, Seen>) -> Res<()> {
    let mut t = Tsv::open(path)?;
    let id = t.col("variant_id")?;
    let mut cols = Vec::new();
    for (name, source) in BLOCKS {
        let at = |end: &str| t.opt_col(&format!("{}_{}", name, end));
        if let (Some(af), Some(an)) = (at("af"), at("an")) {
            cols.push((source, af, an, at("groups"), at("failed_filter")));
        }
    }
    if cols.is_empty() {
        return Err(format!("{} has no population columns (gnomad_genome_af and the like)", path));
    }
    while let Some(row) = t.row()? {
        let key = field(&row, id);
        if !keep.contains(key) {
            continue;
        }
        let s = seen.entry(key.to_string()).or_default();
        for (source, af, an, groups, failed) in &cols {
            let value = block_value(field(&row, *af), field(&row, *an), optional(&row, *groups), false, rule);
            s.add(*source, value, optional(&row, *failed) == "yes", rule);
        }
    }
    Ok(())
}

fn read_links(links: &str, entries: &str, keep: &HashSet<&str>, rule: &Rule, seen: &mut HashMap<String, Seen>,
    counts: &mut Tally) -> Res<()> {
    let mut t = Tsv::open(links)?;
    let c: Vec<usize> = ["variant_id", "pos", "end", "variant_type", "source", "entry_id", "entry_share", "type_match"]
        .iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()
        .map_err(|e| format!("{} (links of a reader before 23 November 2026 have no type_match)", e))?;
    let relation = t.opt_col("relation");
    let mut list: Vec<Link> = Vec::new();
    let mut needed: HashSet<(usize, String)> = HashSet::new();
    let mut unrelated = 0u64;
    while let Some(row) = t.row()? {
        let Some((_, source)) = LISTED.iter().find(|x| x.0 == field(&row, c[4])) else { continue };
        unrelated += (optional(&row, relation) == "unrelated") as u64;
        if !keep.contains(field(&row, c[0])) {
            continue;
        }
        counts.add(format!("links_read:{}", SOURCES[*source]), 1);
        let fit = field(&row, c[7]);
        if !(fit == "same" || fit == "either_direction" || (*source == 9 && fit == "no_type")) {
            counts.add(format!("links_of_other_type:{}", SOURCES[*source]), 1);
            continue;
        }
        let whole = |i: usize| field(&row, c[i]).parse::<i64>()
            .map_err(|_| format!("{}: '{}' is not a position", links, field(&row, c[i])));
        let link = Link { id: field(&row, c[0]).to_string(), pos: whole(1)?, end: whole(2).unwrap_or(0),
            variant_type: field(&row, c[3]).to_string(), source: *source, entry: field(&row, c[5]).to_string(),
            entry_share: num(field(&row, c[6])) };
        needed.insert((link.source, link.entry.clone()));
        list.push(link);
    }
    counts.add("links_marked_unrelated_by_the_reader", unrelated);
    // begin, end, value (as an allele frequency), failed the source's filter
    let mut known: HashMap<(usize, String), (i64, i64, [Option<f64>; 2], bool)> = HashMap::new();
    let mut t = Tsv::open(entries)?;
    let e: Vec<usize> = ["source", "entry_id", "begin", "end", "frequency_unit", "frequency", "number", "failed_filter",
        "groups", "deletion_frequency", "duplication_frequency"].iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
    while let Some(row) = t.row()? {
        let Some((_, source)) = LISTED.iter().find(|x| x.0 == field(&row, e[0])) else { continue };
        let key = (*source, field(&row, e[1]).to_string());
        if !needed.contains(&key) {
            continue;
        }
        let (Ok(begin), Ok(end)) = (field(&row, e[2]).parse::<i64>(), field(&row, e[3]).parse::<i64>()) else {
            counts.add(format!("entries_without_a_place:{}", SOURCES[*source]), 1);
            continue;
        };
        let people = field(&row, e[4]) == "people";
        let number = field(&row, e[6]);
        // DECIPHER counts the deletions and the duplications of a region:
        // slot 0 for a loss, slot 1 for a gain; the others have one value
        let values = if *source == 9 {
            [block_value(field(&row, e[9]), number, "", people, rule),
                block_value(field(&row, e[10]), number, "", people, rule)]
        } else {
            let v = block_value(field(&row, e[5]), number, field(&row, e[8]), people, rule);
            [v, v]
        };
        known.insert(key, (begin, end, values, field(&row, e[7]) == "yes"));
    }
    for l in &list {
        let Some((begin, end, values, failed)) = known.get(&(l.source, l.entry.clone())) else {
            counts.add(format!("links_without_an_entry:{}", SOURCES[l.source]), 1);
            continue;
        };
        if !holds(l.pos, l.end, *begin, *end, l.entry_share, rule) {
            counts.add(format!("links_not_covering_the_record:{}", SOURCES[l.source]), 1);
            continue;
        }
        counts.add(format!("links_counted:{}", SOURCES[l.source]), 1);
        let value = if l.source == 9 {
            match direction(&l.variant_type) { "loss" => values[0], "gain" => values[1], _ => None }
        } else {
            values[0]
        };
        seen.entry(l.id.clone()).or_default().add(l.source, value, *failed, rule);
    }
    Ok(())
}

pub const COLUMNS: [&str; 5] = ["variant_id", "population_verdict", "population_basis", "population_max_af",
    "population_max_source"];

fn four(x: Option<f64>) -> String {
    x.map_or(EMPTY.to_string(), |v| format!("{:.6}", v))
}

pub fn run(a: Args) -> Res<()> {
    let rule = Rule::new(&a)?;
    if a.links.is_some() != a.entries.is_some() {
        return Err("--links and --entries go together".into());
    }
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
    let mut counts = Tally::default();
    if let Some(p) = &a.annotsv {
        read_annotsv(p, &keep, &rule, &mut seen, &mut counts)?;
    }
    if let Some(p) = &a.evidence {
        read_evidence(p, &keep, &rule, &mut seen)?;
    }
    if let (Some(l), Some(e)) = (&a.links, &a.entries) {
        read_links(l, e, &keep, &rule, &mut seen, &mut counts)?;
    }
    let mut out = create(&a.out_table)?;
    let source_columns: Vec<String> = SOURCES.iter().map(|s| format!("paf_{}", s)).collect();
    let header: Vec<&str> = COLUMNS.iter().copied().chain(source_columns.iter().map(String::as_str))
        .chain(["population_failed_filter_max_af", "population_failed_filter_source"]).collect();
    put_str(&mut out, &header)?;
    let mut ids = create(&a.out_ids)?;
    let nothing = Seen::default();
    for id in &order {
        let s = seen.get(id).unwrap_or(&nothing);
        let above: Vec<&str> = (0..N).filter(|i| rule.on[*i] && s.used[*i].map_or(false, |v| v > rule.max_af))
            .map(|i| SOURCES[i]).collect();
        let assessed: Vec<&str> = (0..N).filter(|i| rule.on[*i] && s.used[*i].is_some()).map(|i| SOURCES[i]).collect();
        let top = (0..N).filter(|i| rule.on[*i]).filter_map(|i| s.used[i].map(|v| (v, i)))
            .fold(None, |best: Option<(f64, usize)>, x| if best.map_or(true, |b| x.0 > b.0) { Some(x) } else { best });
        let top_failed = (0..N).filter(|i| rule.on[*i]).filter_map(|i| s.failed[i].map(|v| (v, i)))
            .fold(None, |best: Option<(f64, usize)>, x| if best.map_or(true, |b| x.0 > b.0) { Some(x) } else { best });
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
        if !dropped && top_failed.map_or(false, |x| x.0 > rule.max_af) {
            counts.add("kept_though_above_limit_at_a_site_that_failed_its_filter", 1);
        }
        if !dropped {
            writeln!(ids, "{}", id).map_err(|e| e.to_string())?;
        }
        let mut row = vec![id.clone(), if dropped { "dropped" } else { "kept" }.to_string(), basis,
            four(top.map(|x| x.0)), top.map_or(EMPTY.to_string(), |x| SOURCES[x.1].to_string())];
        row.extend((0..N).map(|i| four(s.used[i])));
        row.extend([four(top_failed.map(|x| x.0)), top_failed.map_or(EMPTY.to_string(), |x| SOURCES[x.1].to_string())]);
        put(&mut out, &row)?;
    }
    out.flush().map_err(|e| e.to_string())?;
    ids.flush().map_err(|e| e.to_string())?;
    let mut rows = vec![
        ("max_af".to_string(), a.max_af.to_string()),
        ("min_alleles".to_string(), a.min_alleles.to_string()),
        ("min_group_an".to_string(), a.min_group_an.to_string()),
        ("groups".to_string(), a.groups.clone()),
        ("min_record_share".to_string(), a.min_record_share.to_string()),
        ("reciprocal".to_string(), a.reciprocal.clone()),
        ("use_failed_filter".to_string(), a.use_failed_filter.clone()),
        ("sources".to_string(), a.sources.clone()),
        ("annotsv_table_given".to_string(), if a.annotsv.is_some() { "yes" } else { "no" }.to_string()),
        ("nirvana_evidence_given".to_string(), if a.evidence.is_some() { "yes" } else { "no" }.to_string()),
        ("nirvana_links_given".to_string(), if a.links.is_some() { "yes" } else { "no" }.to_string()),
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
        Rule { max_af: 0.05, min_alleles: 1000.0, min_group_an: 2000.0,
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
    fn which_values_of_a_block_count() {
        let r = rule();
        // all people, enough alleles
        assert_eq!(block_value("0.02", "5008", ".", false, &r), Some(0.02));
        // too few alleles tested
        assert_eq!(block_value("0.5", "40", ".", false, &r), None);
        // no number given: counts as it is
        assert_eq!(block_value("0.3", ".", ".", false, &r), Some(0.3));
        // a group with enough alleles is higher; a founder group and a small group do not count
        let groups = "afr=0.08/30000/2400/90;asj=0.4/3000/1200/10;eas=0.9/100/90/40;mid=0.5/./././.";
        assert_eq!(block_value("0.02", "150000", groups, false, &r), Some(0.08));
        // people: the number doubles and the frequency becomes an allele frequency
        assert_eq!(block_value("0.0975", "400", ".", true, &r), None);
        let v = block_value("0.0975", "500", ".", true, &r).unwrap();
        assert!((v - 0.05).abs() < 1e-9, "{}", v);
        assert_eq!(block_value(".", "5008", ".", false, &r), None);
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
    fn records_are_dropped_by_any_source_above_the_limit() {
        let dir = std::env::temp_dir().join(format!("population_filter_test_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let ids = file(&dir, "ids.txt", "A\nB\nC\nD\nE\nF\nG\nH\nI\n");
        // A: benign layer 10%; B: gnomAD-SV site 2% with a group of 6%;
        // C: only a site gnomAD filtered; D: benign layer exactly 5% (not above)
        let annotsv = file(&dir, "annotsv.tsv", "variant_id\tannotsv_benign_containing_af_max\tgnomad_sv_status\t\
            gnomad_sv_af\tgnomad_sv_an\tgnomad_sv_grpmax_af\tgnomad_sv_grpmax_an\n\
            A\t0.1\tno_match\t.\t.\t.\t.\n\
            B\t.\tmatched\t0.02\t120000\t0.06\t30000\n\
            C\t.\tmatched_filtered_only\t0.4\t120000\t0.5\t30000\n\
            D\t0.05\tno_match\t.\t.\t.\t.\n\
            Z\t0.9\tno_match\t.\t.\t.\t.\n");
        // E: its own allele at 7% in gnomAD genomes; F: 30% but the site failed gnomAD's filter;
        // G: 1000 Genomes group above the limit
        let evidence = file(&dir, "evidence.tsv", "variant_id\tgnomad_genome_af\tgnomad_genome_an\t\
            gnomad_genome_failed_filter\tgnomad_genome_groups\ttopmed_af\ttopmed_an\ttopmed_failed_filter\t\
            onekg_af\tonekg_an\tonekg_groups\n\
            E\t0.07\t150000\tno\tafr=0.01/40000/400/3\t.\t.\t.\t.\t.\t.\n\
            F\t0.3\t150000\tyes\t.\t0.3\t120000\tyes\t.\t.\t.\n\
            G\t.\t.\t.\t.\t.\t.\t.\t0.01\t5008\teur=0.2/2012/400/.\n");
        // H: a deletion wholly inside a common gnomAD-SV deletion (and a common
        // duplication, another type, and a common deletion that covers half of it);
        // I: a loss inside a gnomAD CNV entry carried by 12% of people
        let links = file(&dir, "links.tsv", "variant_id\tchrom\tpos\tend\tvariant_type\tsource\tentry_id\t\
            mutual_overlap\tentry_share\tallele_specific\ttype_match\trelation\n\
            H\tchr1\t1000\t2000\tdeletion\tgnomad_sv\tBIG_DEL\t0.01\t0.01\t.\tsame\tunrelated\n\
            H\tchr1\t1000\t2000\tdeletion\tgnomad_sv\tBIG_DUP\t0.01\t0.01\t.\tother\tunrelated\n\
            H\tchr1\t1000\t2000\tdeletion\tgnomad_sv\tHALF_DEL\t0.5\t1\t.\tsame\toverlap\n\
            H\tchr1\t1000\t2000\tdeletion\tclinvar\tVCV1\t1\t1\t.\tsame\toverlap\n\
            I\tchr1\t5000\t6000\tcopy_number_loss\tgnomad_cnv\tCNV1\t0.9\t0.9\t.\tsame\toverlap\n\
            I\tchr1\t5000\t6000\tcopy_number_loss\tdecipher\tchr1:4000-7000\t0.3\t0.3\t.\tno_type\tunrelated\n\
            Z\tchr1\t5000\t6000\tcopy_number_loss\tgnomad_cnv\tCNV1\t0.9\t0.9\t.\tsame\toverlap\n");
        let head = "source\tentry_id\tentry_type\tchrom\tbegin\tend\tfrequency_unit\tfrequency\tnumber\tfailed_filter\t\
            groups\tdeletion_frequency\tduplication_frequency\n";
        let entries = file(&dir, "entries.tsv", &format!("{}\
            gnomad_sv\tBIG_DEL\tdeletion\t1\t1\t100000\talleles\t0.2\t120000\tno\t.\t.\t.\n\
            gnomad_sv\tBIG_DUP\tduplication\t1\t1\t100000\talleles\t0.9\t120000\tno\t.\t.\t.\n\
            gnomad_sv\tHALF_DEL\tdeletion\t1\t1501\t2000\talleles\t0.9\t120000\tno\t.\t.\t.\n\
            clinvar\tVCV1\tdeletion\t1\t1001\t2000\t.\t.\t.\t.\t.\t.\t.\n\
            gnomad_cnv\tCNV1\tcopy_number_loss\t1\t4900\t6100\tpeople\t0.12\t.\tno\t.\t.\t.\n\
            decipher\tchr1:4000-7000\t.\t1\t4000\t7000\tpeople\t.\t40\t.\t.\t0.9\t0.5\n", head));
        let at = |n: &str| dir.join(n).display().to_string();
        let args = |sources: &str, reciprocal: &str| Args {
            keep_ids: ids.clone(), annotsv: Some(annotsv.clone()), evidence: Some(evidence.clone()),
            links: Some(links.clone()), entries: Some(entries.clone()), max_af: 0.05, min_alleles: 1000,
            min_group_an: 2000, groups: "afr,amr,eas,eur,nfe,sas".into(), min_record_share: 1.0,
            reciprocal: reciprocal.into(), use_failed_filter: "no".into(), sources: sources.into(),
            out_table: at("out.tsv"), out_ids: at("ids_out.txt"), counts: at("counts.tsv") };
        run(args("all", "no")).unwrap();
        let kept = fs::read_to_string(at("ids_out.txt")).unwrap();
        assert_eq!(kept, "C\nD\nF\n", "{}", kept);
        let table = fs::read_to_string(at("out.tsv")).unwrap();
        let row = |id: &str| table.lines().find(|l| l.starts_with(&format!("{}\t", id))).unwrap().to_string();
        assert!(row("A").contains("\tdropped\tcommon_in:annotsv_benign\t0.100000\tannotsv_benign\t"), "{}", row("A"));
        assert!(row("B").contains("common_in:annotsv_gnomad_sv\t0.060000"), "{}", row("B"));
        assert!(row("C").contains("\tkept\tno_source\t.\t.\t") && row("C").ends_with("0.500000\tannotsv_gnomad_sv"), "{}", row("C"));
        assert!(row("D").contains("\tkept\tassessed_by:annotsv_benign\t0.050000"), "{}", row("D"));
        assert!(row("E").contains("common_in:nirvana_gnomad_genome\t0.070000"), "{}", row("E"));
        assert!(row("F").contains("\tkept\tno_source\t"), "{}", row("F"));
        assert!(row("G").contains("common_in:nirvana_onekg\t0.200000"), "{}", row("G"));
        // the wholly containing deletion counts; the duplication and the half-covering deletion do not
        assert!(row("H").contains("common_in:nirvana_gnomad_sv\t0.200000"), "{}", row("H"));
        // 12% of people is an allele frequency of 6.2%; DECIPHER's 40 people are too few
        assert!(row("I").contains("common_in:nirvana_gnomad_cnv\t0.061917"), "{}", row("I"));
        assert!(!table.contains("\nZ\t"));
        let c = fs::read_to_string(at("counts.tsv")).unwrap();
        for line in ["records_judged\t9", "kept\t3", "dropped\t6", "above_limit:nirvana_gnomad_sv\t1",
            "kept_though_above_limit_at_a_site_that_failed_its_filter\t2", "links_of_other_type:nirvana_gnomad_sv\t1",
            "links_not_covering_the_record:nirvana_gnomad_sv\t1", "links_marked_unrelated_by_the_reader\t3"] {
            assert!(c.lines().any(|l| l == line), "{} not in\n{}", line, c);
        }
        // with a mutual share asked, the big deletion no longer counts for H
        run(args("all", "yes")).unwrap();
        assert!(fs::read_to_string(at("ids_out.txt")).unwrap().contains("H\n"));
        // only the named sources drop
        run(args("annotsv_benign", "no")).unwrap();
        assert_eq!(fs::read_to_string(at("ids_out.txt")).unwrap(), "B\nC\nD\nE\nF\nG\nH\nI\n");
        assert!(run(args("gnomad", "no")).is_err());
        assert!(run(args("all", "maybe")).is_err());
        fs::remove_dir_all(&dir).unwrap();
    }
}
