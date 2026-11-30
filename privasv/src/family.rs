//! Step 3, Filter B: PriVA's pedigree filter, family by family
//! (scripts/pedigree_filtration_per_fam.py at e60ee1a). A record stays
//! in a family when at least one affected member carries it and no
//! unaffected member is homozygous or hemizygous for it. For each kept
//! record and family the evidence later criteria read is written: the
//! source of the proband's allele (PriVA's VariantSource: PATERNAL,
//! MATERNAL, DENOVO, INHERITED, UNKNOWN), carriers among affected and
//! unaffected members, and the parents' status. Per record, the cohort
//! counts are written as well (people and families carrying it).
//! CNV records: a person carries a loss when CN is below the expected
//! copies (2; on X 1 for males; on Y 1 for males) and a gain when above;
//! where CN is missing (most cells of a merged cohort file), GT decides.
//! In merged cohort files a person without the event usually has a
//! missing genotype, not 0/0. PriVA's rule reads missing as unknown, so
//! the source (and PS2, PM6) stays strict; source_if_missing_is_reference
//! gives the source a reader of missing as 0/0 would get, for comparison.
//! FILTER is the default verdict (user, 2026-10-29): a carrier call
//! counts only when it passed, by the person's own filter (FORMAT
//! TP_FILTER of the TruPath merge, else FT) or, where that is empty, by
//! the record's FILTER; a failed carrier call is read as missing.
use crate::gt::{self, Gt};
use crate::io::{create, put, put_str, read_ids, write_counts, Res};
use crate::ped::{Ped, Person};
use crate::vcf::{chrom_type, Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    #[arg(long)]
    pub vcf: String,
    #[arg(long)]
    pub ped: String,
    /// sv: genotypes from GT; cnv: carriers from CN
    #[arg(long, default_value = "sv")]
    pub kind: String,
    /// Only records whose ID is listed (Filter A's output)
    #[arg(long)]
    pub keep_ids: Option<String>,
    #[arg(long)]
    pub out_evidence: String,
    #[arg(long)]
    pub out_cohort: String,
    #[arg(long)]
    pub out_ids: String,
    #[arg(long)]
    pub counts: String,
    /// Count carrier calls that failed their filter as carriers anyway
    #[arg(long)]
    pub keep_failed_calls: bool,
}

pub const EVIDENCE_COLUMNS: [&str; 27] = [
    "variant_id", "family", "chrom_type", "members_in_vcf", "affected_members",
    "affected_carriers", "affected_noncarriers", "unaffected_members",
    "unaffected_carriers", "proband", "proband_sex", "proband_zygosity",
    "father_status", "mother_status", "father_affected", "mother_affected",
    "source", "transmitting_parent", "transmitting_parent_affected",
    "other_affected_carriers", "family_kind", "carriers_in_family",
    "source_if_missing_is_reference", "affected_hom_or_hemi_carriers",
    "affected_two_copy_carriers", "affected_male_one_copy", "affected_female_one_copy",
];

/// PriVA's patient sexes for the ranking (acmg_scoring.rs): male "1", "1.0",
/// "m" or "male"; female "2", "2.0", "f" or "female"; anything else neither.
fn patient_sex(sex: &str) -> (bool, bool) {
    let s = sex.trim().to_ascii_lowercase();
    (["1", "1.0", "m", "male"].contains(&s.as_str()), ["2", "2.0", "f", "female"].contains(&s.as_str()))
}

fn expected_copies(ct: &str, sex: &str) -> u32 {
    match (ct, sex) {
        ("X", "1") => 1,
        ("Y", "1") => 1,
        ("Y", _) => 0,
        _ => 2,
    }
}

/// PriVA's VariantSource.determine_source.
pub fn source(ct: &str, proband_sex: &str, p: &Option<Gt>, f: &Option<Gt>, m: &Option<Gt>) -> &'static str {
    if !gt::has_variant(p) {
        return "UNKNOWN";
    }
    let autosomal = |f: &Option<Gt>, m: &Option<Gt>| -> &'static str {
        if !gt::complete(f) || !gt::complete(m) {
            if gt::has_variant(f) || gt::has_variant(m) { "INHERITED" } else { "UNKNOWN" }
        } else {
            match (gt::has_variant(f), gt::has_variant(m)) {
                (false, false) => "DENOVO",
                (true, false) => "PATERNAL",
                (false, true) => "MATERNAL",
                (true, true) => "INHERITED",
            }
        }
    };
    match ct {
        "X" => {
            if proband_sex == "1" {
                // a male's X comes from his mother
                if !gt::complete(m) { "UNKNOWN" } else if gt::has_variant(m) { "MATERNAL" } else { "DENOVO" }
            } else if proband_sex == "2" {
                autosomal(f, m)
            } else {
                "UNKNOWN"
            }
        }
        "Y" => {
            if proband_sex == "1" {
                if !gt::complete(f) { "UNKNOWN" } else if gt::has_variant(f) { "PATERNAL" } else { "DENOVO" }
            } else {
                "UNKNOWN"
            }
        }
        _ => autosomal(f, m),
    }
}

fn parent_status(id: &str, col: &HashMap<String, usize>, gts: &[Option<Gt>]) -> &'static str {
    if id.is_empty() || id == "0" {
        return "not_sequenced";
    }
    match col.get(id) {
        None => "not_sequenced",
        Some(i) => {
            let g = &gts[*i];
            if gt::carrier(g) { "carrier" } else if gt::complete(g) { "non_carrier" } else { "missing" }
        }
    }
}

fn family_kind(members: &[&Person], proband: Option<&Person>, col: &HashMap<String, usize>) -> &'static str {
    let Some(p) = proband else { return "no_affected_member" };
    let f = col.contains_key(&p.father);
    let m = col.contains_key(&p.mother);
    match (f, m, members.len()) {
        (true, true, 3) => "trio",
        (true, true, _) => "trio_plus",
        (true, false, _) | (false, true, _) => "duo",
        _ if members.len() == 1 => "singleton",
        _ => "no_parents",
    }
}

pub fn run(a: Args) -> Res<()> {
    let ped = Ped::read(&a.ped)?;
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    let cnv = a.kind == "cnv";
    let mut vcf = Vcf::open(&a.vcf)?;
    let col: HashMap<String, usize> = vcf.samples.iter().enumerate().map(|(i, s)| (s.clone(), i)).collect();
    let sex: Vec<String> = vcf.samples.iter().map(|s| ped.person(s).map(|p| p.sex.clone()).unwrap_or_default()).collect();
    let fams: Vec<(String, Vec<&Person>, Option<&Person>)> = ped
        .families
        .iter()
        .map(|f| {
            let m: Vec<&Person> = ped.members(f).into_iter().filter(|p| col.contains_key(&p.id)).collect();
            (f.clone(), m, ped.proband(f))
        })
        .collect();
    let mut ev = create(&a.out_evidence)?;
    put_str(&mut ev, &EVIDENCE_COLUMNS)?;
    let mut co = create(&a.out_cohort)?;
    put_str(&mut co, &["variant_id", "people_called", "people_with_record", "affected_with_record",
        "unaffected_with_record", "families_with_record", "families_kept"])?;
    let mut ids = create(&a.out_ids)?;
    let (mut read, mut considered, mut pairs_with_carrier, mut kept_pairs) = (0u64, 0u64, 0u64, 0u64);
    let (mut drop_no_affected, mut drop_unaffected_hom, mut kept_records) = (0u64, 0u64, 0u64);
    let mut by_source: HashMap<&'static str, u64> = HashMap::new();
    let (mut failed_calls, mut passed_calls) = (0u64, 0u64);
    while let Some(line) = vcf.next_line()? {
        read += 1;
        let r = Rec::parse(&line)?;
        let id = r.id();
        if let Some(k) = &keep {
            if !k.contains(&id) {
                continue;
            }
        }
        considered += 1;
        let ct = chrom_type(r.chrom());
        let t = r.sv_type();
        let loss = matches!(t.as_str(), "DEL" | "LOSS");
        let gti = r.format_index("GT");
        let cni = r.format_index("CN");
        let fti = r.format_index("TP_FILTER").or_else(|| r.format_index("FT"));
        let record_pass = matches!(r.f[6], "PASS" | ".");
        let gts: Vec<Option<Gt>> = (0..vcf.samples.len())
            .map(|i| {
                let cn = if cnv {
                    cni.and_then(|c| r.sample_value(i, c)).and_then(|v| v.parse::<f64>().ok())
                } else {
                    None
                };
                let g = match cn {
                    Some(_) => gt::from_copy_number(cn, expected_copies(ct, &sex[i]), loss),
                    None => gti.and_then(|g| r.sample_value(i, g)).and_then(gt::parse),
                };
                (i, g)
            })
            .map(|(i, g)| {
                if a.keep_failed_calls || !gt::carrier(&g) {
                    return g;
                }
                let pass = match fti.and_then(|k| r.sample_value(i, k)) {
                    Some(v) if !v.is_empty() && v != "." => v == "PASS",
                    _ => record_pass,
                };
                if pass {
                    passed_calls += 1;
                    g
                } else {
                    failed_calls += 1;
                    None
                }
            })
            .collect();
        let pheno = |id: &str| ped.person(id).map(|p| p.phenotype.as_str()).unwrap_or("0");
        let called = gts.iter().filter(|g| gt::complete(g)).count();
        let with: Vec<usize> = (0..gts.len()).filter(|i| gt::carrier(&gts[*i])).collect();
        let aff_with = with.iter().filter(|i| pheno(&vcf.samples[**i]) == "2").count();
        let unaff_with = with.iter().filter(|i| pheno(&vcf.samples[**i]) == "1").count();
        let (mut fam_with, mut fam_kept) = (0u64, 0u64);
        for (fam, members, proband) in &fams {
            let g = |p: &Person| &gts[col[&p.id]];
            let carriers = members.iter().filter(|p| gt::carrier(g(p))).count();
            if carriers == 0 {
                continue;
            }
            fam_with += 1;
            pairs_with_carrier += 1;
            let affected: Vec<&&Person> = members.iter().filter(|p| p.phenotype == "2").collect();
            let unaffected: Vec<&&Person> = members.iter().filter(|p| p.phenotype == "1").collect();
            let patient_carrier = affected.iter().any(|p| gt::carrier(g(p)));
            let control_hom = unaffected.iter().any(|p| gt::hom_or_hemi(g(p)));
            if !patient_carrier {
                drop_no_affected += 1;
                continue;
            }
            if control_hom {
                drop_unaffected_hom += 1;
                continue;
            }
            fam_kept += 1;
            kept_pairs += 1;
            let none: Option<Gt> = None;
            let (pid, psex, pg) = match proband {
                Some(p) if col.contains_key(&p.id) => (p.id.clone(), p.sex.clone(), g(p).clone()),
                Some(p) => (p.id.clone(), p.sex.clone(), none.clone()),
                None => ("-".to_string(), "0".to_string(), none.clone()),
            };
            let (fid, mid) = proband.map(|p| (p.father.clone(), p.mother.clone())).unwrap_or_default();
            let fg = col.get(&fid).map(|i| gts[*i].clone()).unwrap_or(None);
            let mg = col.get(&mid).map(|i| gts[*i].clone()).unwrap_or(None);
            let src = source(ct, &psex, &pg, &fg, &mg);
            let as_ref = |g: &Option<Gt>, sequenced: bool| -> Option<Gt> {
                if sequenced && !gt::complete(g) && !gt::carrier(g) { Some(vec![Some(0)]) } else { g.clone() }
            };
            let src_ref = source(ct, &psex, &pg, &as_ref(&fg, col.contains_key(&fid)), &as_ref(&mg, col.contains_key(&mid)));
            *by_source.entry(src).or_default() += 1;
            let (fc, mc) = (gt::has_variant(&fg), gt::has_variant(&mg));
            let transmitting = match (src, fc, mc) {
                ("PATERNAL", _, _) => "father",
                ("MATERNAL", _, _) => "mother",
                ("INHERITED", true, true) => "both",
                ("INHERITED", true, false) => "father",
                ("INHERITED", false, true) => "mother",
                ("DENOVO", _, _) => "none",
                _ => "unknown",
            };
            let tp_aff = match transmitting {
                "father" => pheno(&fid).to_string(),
                "mother" => pheno(&mid).to_string(),
                "both" => format!("{},{}", pheno(&fid), pheno(&mid)),
                _ => ".".to_string(),
            };
            let aff_non = affected.iter().filter(|p| gt::complete(g(p)) && !gt::carrier(g(p))).count();
            let other_aff = affected.iter().filter(|p| p.id != pid && gt::carrier(g(p))).count();
            // PriVA's copies of the ranking's one-copy penalty (privasv 0.21.0): patients
            // holding allele 1 twice, and whether a male or a female patient holds it once
            let copies = |p: &Person| gt::allele_one_copies(g(p));
            let two_copy = affected.iter().filter(|p| copies(p) >= 2).count();
            let one_copy_of = |male: bool| affected.iter()
                .any(|p| copies(p) == 1 && if male { patient_sex(&p.sex).0 } else { patient_sex(&p.sex).1 });
            let yes = |b: bool| if b { "yes" } else { "no" }.to_string();
            let row = vec![
                id.clone(), fam.clone(), ct.to_string(), members.len().to_string(), affected.len().to_string(),
                affected.iter().filter(|p| gt::carrier(g(p))).count().to_string(), aff_non.to_string(),
                unaffected.len().to_string(), unaffected.iter().filter(|p| gt::carrier(g(p))).count().to_string(),
                pid.clone(), psex, gt::zygosity(&pg).to_string(),
                parent_status(&fid, &col, &gts).to_string(), parent_status(&mid, &col, &gts).to_string(),
                pheno(&fid).to_string(), pheno(&mid).to_string(), src.to_string(), transmitting.to_string(),
                tp_aff, other_aff.to_string(), family_kind(members, *proband, &col).to_string(), carriers.to_string(),
                src_ref.to_string(), affected.iter().filter(|p| gt::hom_or_hemi(g(p))).count().to_string(),
                two_copy.to_string(), yes(one_copy_of(true)), yes(one_copy_of(false)),
            ];
            *by_source.entry(match src_ref {
                "DENOVO" => "if_missing_is_reference:DENOVO",
                "PATERNAL" => "if_missing_is_reference:PATERNAL",
                "MATERNAL" => "if_missing_is_reference:MATERNAL",
                "INHERITED" => "if_missing_is_reference:INHERITED",
                _ => "if_missing_is_reference:UNKNOWN",
            }).or_default() += 1;
            put(&mut ev, &row)?;
        }
        if fam_kept > 0 {
            kept_records += 1;
            writeln!(ids, "{}", id).map_err(|e| e.to_string())?;
        }
        put(&mut co, &[id, called.to_string(), with.len().to_string(), aff_with.to_string(),
            unaff_with.to_string(), fam_with.to_string(), fam_kept.to_string()])?;
    }
    ev.flush().map_err(|e| e.to_string())?;
    co.flush().map_err(|e| e.to_string())?;
    ids.flush().map_err(|e| e.to_string())?;
    let mut counts = vec![
        ("records_read".to_string(), read.to_string()),
        ("records_considered".to_string(), considered.to_string()),
        ("carrier_calls_passed_filter".to_string(), passed_calls.to_string()),
        ("carrier_calls_failed_filter_read_as_missing".to_string(), failed_calls.to_string()),
        ("families".to_string(), fams.len().to_string()),
        ("record_family_pairs_with_a_carrier".to_string(), pairs_with_carrier.to_string()),
        ("dropped_no_affected_carrier".to_string(), drop_no_affected.to_string()),
        ("dropped_unaffected_hom_or_hemi".to_string(), drop_unaffected_hom.to_string()),
        ("kept_record_family_pairs".to_string(), kept_pairs.to_string()),
        ("kept_records".to_string(), kept_records.to_string()),
    ];
    let mut s: Vec<_> = by_source.into_iter().collect();
    s.sort();
    for (k, v) in s {
        counts.push((format!("source:{}", k), v.to_string()));
    }
    write_counts(&a.counts, &counts)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn g(s: &str) -> Option<Gt> { gt::parse(s) }
    #[test]
    fn priva_sources() {
        assert_eq!(source("AUTOSOMAL", "2", &g("0/1"), &g("0/0"), &g("0/0")), "DENOVO");
        assert_eq!(source("AUTOSOMAL", "2", &g("0/1"), &g("0/1"), &g("0/0")), "PATERNAL");
        assert_eq!(source("AUTOSOMAL", "2", &g("0/1"), &g("0/0"), &g("1/1")), "MATERNAL");
        assert_eq!(source("AUTOSOMAL", "2", &g("1/1"), &g("0/1"), &g("0/1")), "INHERITED");
        assert_eq!(source("AUTOSOMAL", "2", &g("0/1"), &None, &g("0/1")), "INHERITED");
        assert_eq!(source("AUTOSOMAL", "2", &g("0/1"), &None, &g("0/0")), "UNKNOWN");
        assert_eq!(source("AUTOSOMAL", "2", &g("0/0"), &g("0/1"), &g("0/1")), "UNKNOWN");
        assert_eq!(source("X", "1", &g("1"), &g("0"), &g("0/1")), "MATERNAL");
        assert_eq!(source("X", "1", &g("1"), &g("1"), &g("0/0")), "DENOVO");
        assert_eq!(source("Y", "1", &g("1"), &g("1"), &g("0/0")), "PATERNAL");
        assert_eq!(source("AUTOSOMAL", "2", &g("./1"), &g("0/0"), &g("0/0")), "UNKNOWN");
    }
    #[test]
    fn priva_genotype_tests() {
        assert!(gt::hom_or_hemi(&g("1/1")) && gt::hom_or_hemi(&g("1")) && !gt::hom_or_hemi(&g("0/1")));
        assert!(!gt::hom_or_hemi(&g("./.")) && !gt::hom_or_hemi(&g("0/0")));
        assert!(gt::carrier(&g("./1")) && gt::carrier(&g("0/2")) && !gt::carrier(&g("0/0")));
        assert!(gt::hom_or_hemi(&gt::from_copy_number(Some(0.0), 2, true)));
        assert!(gt::carrier(&gt::from_copy_number(Some(1.0), 2, true)) && !gt::hom_or_hemi(&gt::from_copy_number(Some(1.0), 2, true)));
        assert!(gt::hom_or_hemi(&gt::from_copy_number(Some(2.0), 1, false)));
        assert!(!gt::carrier(&gt::from_copy_number(Some(2.0), 2, false)));
        assert!(gt::from_copy_number(None, 2, true).is_none());
        // PriVA's copy count of the ranking: a male's single "1" is one copy, "1/1" two
        assert_eq!([g("0/1"), g("1"), g("1/1"), g("1|1"), g("./."), g("0/0"), g("./1"), None]
            .iter().map(gt::allele_one_copies).collect::<Vec<_>>(), [1, 1, 2, 2, 0, 0, 1, 0]);
        assert_eq!([patient_sex("1"), patient_sex("Male"), patient_sex(" 2 "), patient_sex("0")],
            [(true, false), (true, false), (false, true), (false, false)]);
    }
}
