//! pp1-segregation: PriVA's co-segregation counts of a record over the
//! families of a second, multi-family VCF (PriVA --pp1_vcf and --pp1_ped;
//! rust/src/acmg_step/find_cosegregation_vars.rs at dd377a6f:
//! check_variant_presence, read_families, segregate). The step runs only
//! when both files are given; without them PP1 stays 0, as in PriVA.
//!
//! Per record and family (PriVA's rule, unchanged):
//!   - an affected member who does not carry the record, or whose genotype
//!     is missing, drops the record for all families;
//!   - an unaffected member who is homozygous or hemizygous drops it;
//!   - no unaffected carrier: the family's affected members count as
//!     affected_segregated, its unaffected members who are not a parent as
//!     unaffected_segregated (and both by sex);
//!   - an unaffected carrier: if an affected member is heterozygous the
//!     record is dropped, else the affected count as affected_homozygous
//!     and the non-parent unaffected as unaffected_nonhomo.
//! On X and Y a member of unknown sex is skipped. Only allele 1 counts.
//!
//! Difference from PriVA, because these are SV records: a record is named
//! by its ID (PriVA: chrom:pos:ref-alt), so the PP1 VCF must come from the
//! same merge as the cohort file; and a carrier call that failed its filter
//! is read as missing, as in the family step (--keep-failed-calls).
//!
//! The points and the strength (pp1_strength) are computed in sv-class
//! from these counts and the gene's inheritance (PriVA pp1_criteria_with).
use crate::controls::calls;
use crate::io::{create, put_str, read_ids, write_counts, Res};
use crate::ped::Ped;
use crate::sv::Inh;
use crate::text::Tally;
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::HashSet;
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Multi-family VCF with the records of the cohort file (same record IDs)
    #[arg(long)]
    pub vcf: String,
    /// Its pedigree: family, person, father, mother, sex, affected
    #[arg(long)]
    pub ped: String,
    /// Only these records
    #[arg(long)]
    pub keep_ids: Option<String>,
    /// Read carrier calls that failed their filter as called
    #[arg(long)]
    pub keep_failed_calls: bool,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub counts: String,
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Presence { None, False, True, Heterozygous, Homozygous, Hemizygous }

impl Presence {
    fn truthy(self) -> bool {
        !matches!(self, Presence::None | Presence::False)
    }
}

/// PriVA's check_variant_presence. `sex`: Some(1) male, Some(2) female.
pub fn presence(gt: &str, sex: Option<u8>, chromosome: &str) -> Presence {
    let alleles: Vec<u32> = gt.split(|c| c == '/' || c == '|').filter_map(|a| a.parse().ok()).collect();
    if alleles.is_empty() {
        return Presence::None;
    }
    let count = alleles.iter().filter(|a| **a == 1).count();
    match (chromosome, sex) {
        ("Y", Some(1)) if count >= 1 => Presence::True,
        ("Y", Some(1) | Some(2)) => Presence::False,
        ("Y", _) => Presence::None,
        ("X", Some(1)) if count >= 1 => Presence::Hemizygous,
        ("X", Some(1)) => Presence::False,
        ("X", None) => Presence::None,
        _ if count > 1 => Presence::Homozygous,
        _ if count == 1 => Presence::Heterozygous,
        _ => Presence::False,
    }
}

/// PriVA's counts, in the order of its SegregationCounts::values.
#[derive(Default, Clone, Copy, PartialEq, Debug)]
pub struct Counts {
    pub affected: i64,
    pub unaffected: i64,
    pub affected_hom: i64,
    pub unaffected_nonhom: i64,
    pub male_affected: i64,
    pub male_unaffected: i64,
    pub female_affected: i64,
    pub female_unaffected: i64,
}

struct Family {
    /// (column in the VCF, sex)
    affected: Vec<(usize, Option<u8>)>,
    unaffected: Vec<(usize, Option<u8>, bool)>,
}

fn sex(text: &str) -> Option<u8> {
    match text { "1" => Some(1), "2" => Some(2), _ => None }
}

/// The counts of one record, or None when some family does not segregate.
fn segregate(cells: &[&str], families: &[Family], chromosome: &str) -> Option<Counts> {
    let sex_linked = chromosome == "X" || chromosome == "Y";
    let mut c = Counts::default();
    for family in families {
        let mut affected: Vec<Presence> = Vec::new();
        let (mut male_affected, mut female_affected) = (0, 0);
        for (column, sex) in &family.affected {
            if sex_linked && sex.is_none() {
                continue;
            }
            let p = presence(cells[*column], *sex, chromosome);
            if !p.truthy() {
                return None;
            }
            affected.push(p);
            match sex { Some(1) => male_affected += 1, Some(2) => female_affected += 1, _ => {} }
        }
        let mut controls: Vec<Presence> = Vec::new();
        let (mut nonparental, mut male_nonparental, mut female_nonparental) = (0, 0, 0);
        for (column, sex, parent) in &family.unaffected {
            if sex_linked && sex.is_none() {
                continue;
            }
            let p = presence(cells[*column], *sex, chromosome);
            if matches!(p, Presence::Homozygous | Presence::Hemizygous) {
                return None;
            }
            controls.push(p);
            if !parent {
                nonparental += 1;
                match sex { Some(1) => male_nonparental += 1, Some(2) => female_nonparental += 1, _ => {} }
            }
        }
        if !controls.iter().any(|p| p.truthy()) {
            c.affected += affected.len() as i64;
            c.unaffected += nonparental;
            c.male_affected += male_affected;
            c.male_unaffected += male_nonparental;
            c.female_affected += female_affected;
            c.female_unaffected += female_nonparental;
        } else if affected.contains(&Presence::Heterozygous) {
            return None;
        } else {
            c.affected_hom += affected.len() as i64;
            c.unaffected_nonhom += nonparental;
        }
    }
    Some(c)
}

/// PriVA's PP1 points and strength (pp1_criteria_with): 0, or 1 (1 to 1.9
/// points), 2 (2 to 3.9), 3 (4 or more).
pub fn pp1_strength(c: &Counts, inh: &Inh, chrom_type: &str) -> u8 {
    let valid = inh.g();
    let n = |b: bool| if b { 1i64 } else { 0 };
    let recessive = n(valid && inh.recessive);
    let x_recessive = n(valid && inh.xlr);
    let x_dominant = n(valid && inh.xld && !inh.recessive);
    let dominant = n(valid && inh.dominant && !inh.recessive);
    let autosomal = n(chrom_type == "AUTOSOMAL");
    let x = n(chrom_type == "X");
    let points = (autosomal * recessive * c.affected * 2) as f64 + (autosomal * recessive * c.unaffected) as f64 * 0.4
        + (x * x_recessive * (c.male_affected + c.male_unaffected)) as f64
        + (x * x_dominant * (c.male_affected + c.male_unaffected + c.female_affected + c.female_unaffected)) as f64
        + (autosomal * dominant * (c.affected + c.unaffected + c.affected_hom + c.unaffected_nonhom)) as f64;
    let mut v = 0;
    if (1.0..=1.9).contains(&points) { v = 1; }
    if (2.0..=3.9).contains(&points) { v = 2; }
    if points >= 4.0 { v = 3; }
    v
}

pub const COLUMNS: [&str; 8] = ["affected_segregated", "unaffected_segregated", "affected_homozygous",
    "unaffected_nonhomo", "male_affected_segregated", "male_unaffected_segregated", "female_affected_segregated",
    "female_unaffected_segregated"];

pub fn run(a: Args) -> Res<()> {
    let ped = Ped::read(&a.ped)?;
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    let mut vcf = Vcf::open(&a.vcf)?;
    let column = |id: &str| vcf.samples.iter().position(|s| s == id)
        .ok_or(format!("the PP1 pedigree names a person the PP1 VCF does not hold (family {})",
            ped.person(id).map_or("?", |p| p.family.as_str())));
    let mut families: Vec<Family> = Vec::new();
    for name in &ped.families {
        let members = ped.members(name);
        // PriVA: the first father and the first mother named in the family
        let named = |pick: fn(&crate::ped::Person) -> &str| members.iter().map(|p| pick(p))
            .find(|x| !matches!(*x, "" | "0" | "." | "-")).map(str::to_string);
        let parents: Vec<String> = [named(|p| &p.father), named(|p| &p.mother)].into_iter().flatten().collect();
        let mut family = Family { affected: Vec::new(), unaffected: Vec::new() };
        for p in members {
            match p.phenotype.as_str() {
                "2" => family.affected.push((column(&p.id)?, sex(&p.sex))),
                "1" => family.unaffected.push((column(&p.id)?, sex(&p.sex), parents.contains(&p.id))),
                _ => {}
            }
        }
        families.push(family);
    }
    let mut out = create(&a.out)?;
    let mut header = vec!["variant_id"];
    header.extend(COLUMNS);
    put_str(&mut out, &header)?;
    let mut counts = Tally::default();
    for name in ["records", "records_that_segregate_in_every_family"] {
        counts.add(name, 0);
    }
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        let id = r.id();
        if keep.as_ref().is_some_and(|k| !k.contains(&id)) {
            continue;
        }
        counts.add("records", 1);
        let cells = calls(&r, vcf.samples.len(), a.keep_failed_calls);
        let chromosome = r.chrom().trim_start_matches("chr").to_ascii_uppercase();
        if let Some(c) = segregate(&cells, &families, &chromosome) {
            counts.add("records_that_segregate_in_every_family", 1);
            let v = [c.affected, c.unaffected, c.affected_hom, c.unaffected_nonhom, c.male_affected, c.male_unaffected,
                c.female_affected, c.female_unaffected].map(|x| x.to_string());
            let mut row = vec![id.as_str()];
            row.extend(v.iter().map(String::as_str));
            put_str(&mut out, &row)?;
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut rows = vec![("families".to_string(), families.len().to_string())];
    rows.extend(counts.rows());
    write_counts(&a.counts, &rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn presence_and_points() {
        assert_eq!(presence("0/1", Some(2), "1"), Presence::Heterozygous);
        assert_eq!(presence("1|1", None, "1"), Presence::Homozygous);
        assert_eq!(presence("./.", Some(1), "1"), Presence::None);
        assert_eq!(presence("0/0", Some(1), "1"), Presence::False);
        assert_eq!(presence("1", Some(1), "X"), Presence::Hemizygous);
        assert_eq!(presence("0/1", Some(2), "X"), Presence::Heterozygous);
        assert_eq!(presence("0/1", None, "X"), Presence::None);
        assert_eq!(presence("1", Some(1), "Y"), Presence::True);
        assert_eq!(presence("1", Some(2), "Y"), Presence::False);
        let dominant = Inh { dominant: true, mendelian: true, known: true, ..Default::default() };
        let recessive = Inh { recessive: true, mendelian: true, known: true, ..Default::default() };
        let c = Counts { affected: 3, unaffected: 1, ..Default::default() };
        assert_eq!(pp1_strength(&c, &dominant, "AUTOSOMAL"), 3); // 4 points
        assert_eq!(pp1_strength(&c, &recessive, "AUTOSOMAL"), 3); // 6.4 points
        assert_eq!(pp1_strength(&Counts { affected: 1, ..Default::default() }, &dominant, "AUTOSOMAL"), 1);
        assert_eq!(pp1_strength(&Counts { affected: 1, ..Default::default() }, &recessive, "AUTOSOMAL"), 2);
        assert_eq!(pp1_strength(&c, &dominant, "X"), 0);
        let incomplete = Inh { dominant: true, mendelian: true, incomplete: true, known: true, ..Default::default() };
        assert_eq!(pp1_strength(&c, &incomplete, "AUTOSOMAL"), 0);
    }

    #[test]
    fn segregation_over_families() {
        let dir = std::env::temp_dir().join(format!("privasv_pp1_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_string_lossy().into_owned();
        // F1: two affected children, unaffected parents and an unaffected aunt; F2: one affected, no relatives
        fs::write(f("ped"), "F1 c1 fa mo 1 2\nF1 c2 fa mo 2 2\nF1 fa 0 0 1 1\nF1 mo 0 0 2 1\nF1 aunt 0 0 2 1\nF2 p 0 0 1 2\n").unwrap();
        fs::write(f("in.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tc1\tc2\tfa\tmo\taunt\tp\n\
            chr1\t100\tSEG\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/1\t0/1\t0/0\t0/0\t0/0\t0/1\n\
            chr1\t300\tMISS\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=400\tGT\t0/1\t0/0\t0/0\t0/0\t0/0\t0/1\n\
            chr1\t500\tREC\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=600\tGT\t1/1\t1/1\t0/1\t0/1\t0/0\t1/1\n\
            chr1\t700\tCARR\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=800\tGT\t0/1\t0/1\t0/1\t0/0\t0/0\t0/1\n\
            chr1\t900\tGAP\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=950\tGT\t0/1\t./.\t0/0\t0/0\t0/0\t0/1\n").unwrap();
        run(Args { vcf: f("in.vcf"), ped: f("ped"), keep_ids: None, keep_failed_calls: false, out: f("out.tsv"),
            counts: f("counts.tsv") }).unwrap();
        let out = fs::read_to_string(f("out.tsv")).unwrap();
        let row = |id: &str| out.lines().find(|l| l.starts_with(&format!("{}\t", id))).map(str::to_string);
        // three affected in all; the aunt is the only unaffected member who is not a parent
        assert_eq!(row("SEG").unwrap(), "SEG\t3\t1\t0\t0\t2\t0\t1\t1");
        assert!(row("MISS").is_none() && row("CARR").is_none() && row("GAP").is_none());
        // F1 has unaffected carriers and no heterozygous patient: homozygous counts; F2 has none: segregated
        assert_eq!(row("REC").unwrap(), "REC\t1\t0\t2\t1\t1\t0\t0\t0");
        let counts = fs::read_to_string(f("counts.tsv")).unwrap();
        assert!(counts.contains("records\t5") && counts.contains("records_that_segregate_in_every_family\t2"), "{}", counts);
        fs::remove_dir_all(&dir).unwrap();
    }
}
