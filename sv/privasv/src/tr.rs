//! TR records (DRAGEN repeat genotyper, 77 disease loci) of one merged cohort
//! repeat VCF, merged before this pipeline: each allele's
//! repeat count (FORMAT/REPCN) against the STRchive ranges of its locus
//! (benign_max, intermediate_min..intermediate_max, pathogenic_min), and
//! the genotype under the locus' inheritance: dominant (AD, XD) needs one
//! pathogenic-range allele; recessive (AR) two; XR one in a male (one X)
//! or two in a female. Loci are matched to STRchive by chromosome and
//! overlap of coordinates (DRAGEN's IDs are not STRchive's). Length alone
//! cannot classify a locus whose pathogenic motif differs from its
//! reference motif (for example RFC1), nor one whose DRAGEN repeat unit
//! is not as long as STRchive's motif: such loci are not assessed.
//! FILTER is the default verdict (user, 2026-10-29): a person's failed call
//! must be missing in the merged file, or is read as missing from FORMAT
//! TP_FILTER, else FT. The record's FILTER is not read: in a merged file it
//! joins the filters of every person. Each locus must have one record: a file
//! with two records for a locus stops the run.
//! Class, per family with an affected member outside the normal range:
//!   Pathogenic              the proband's genotype is in the pathogenic
//!                           range and no unaffected member has it
//!   Uncertain significance  intermediate range, between the benign and
//!                           pathogenic ranges, one pathogenic allele at
//!                           a recessive locus, or a pathogenic genotype
//!                           also seen in an unaffected member
use crate::io::{create, field, put, put_str, write_counts, Res, Tsv};
use crate::ped::Ped;
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::{HashMap, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Merged cohort repeat VCF
    #[arg(long)]
    pub vcf: String,
    #[arg(long)]
    pub ped: String,
    /// STRchive loci as a table (id, gene, chrom, start_hg38, stop_hg38,
    /// motif_len, benign_max, intermediate_min, intermediate_max,
    /// pathogenic_min, inheritance, disease)
    #[arg(long)]
    pub strchive: String,
    #[arg(long)]
    pub out: String,
    #[arg(long)]
    pub out_loci: String,
    /// A pathogenic-range genotype in more unrelated families than this
    /// is called uncertain (likely a range or counting mismatch)
    #[arg(long, default_value_t = 2)]
    pub max_cohort_families: usize,
    /// Folder for one prioritized table per family (user, 1 December 2026:
    /// "Yes, build them"): <family>_TR_Prioritized.tsv, the family's rows
    /// sorted by class (pathogenic first), then locus; no new scoring
    #[arg(long)]
    pub per_family_dir: Option<String>,
    #[arg(long)]
    pub counts: String,
}

#[derive(Clone)]
#[allow(dead_code)]
pub struct Locus {
    pub id: String,
    pub gene: String,
    pub chrom: String,
    pub start: u64,
    pub stop: u64,
    pub motif_len: String,
    pub benign_max: Option<u32>,
    pub inter_min: Option<u32>,
    pub inter_max: Option<u32>,
    pub path_min: Option<u32>,
    pub inheritance: String,
    pub disease: String,
    pub ref_motifs: String,
    pub path_motifs: String,
}

fn opt(s: &str) -> Option<u32> {
    s.parse::<f64>().ok().map(|v| v as u32)
}

pub fn load(path: &str) -> Res<Vec<Locus>> {
    let mut t = Tsv::open(path)?;
    let c: Vec<usize> = ["id", "gene", "chrom", "start_hg38", "stop_hg38", "motif_len", "benign_max",
        "intermediate_min", "intermediate_max", "pathogenic_min", "inheritance", "disease"]
        .iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
    let rm = t.opt_col("reference_motif_reference_orientation");
    let pm = t.opt_col("pathogenic_motif_reference_orientation");
    let mut v = Vec::new();
    while let Some(r) = t.row()? {
        let (Ok(s), Ok(e)) = (field(&r, c[3]).parse::<u64>(), field(&r, c[4]).parse::<u64>()) else { continue };
        v.push(Locus {
            id: field(&r, c[0]).into(), gene: field(&r, c[1]).into(), chrom: field(&r, c[2]).into(),
            start: s, stop: e, motif_len: field(&r, c[5]).into(), benign_max: opt(field(&r, c[6])),
            inter_min: opt(field(&r, c[7])), inter_max: opt(field(&r, c[8])), path_min: opt(field(&r, c[9])),
            inheritance: field(&r, c[10]).into(), disease: field(&r, c[11]).into(),
            ref_motifs: rm.map(|i| field(&r, i).to_string()).unwrap_or(".".into()),
            path_motifs: pm.map(|i| field(&r, i).to_string()).unwrap_or(".".into()),
        });
    }
    Ok(v)
}

fn motif_set(s: &str) -> Vec<String> {
    let mut v: Vec<String> = s.split(',').map(|m| m.trim().to_ascii_uppercase())
        .filter(|m| !m.is_empty() && m != ".").collect();
    v.sort();
    v.dedup();
    v
}

/// The same motif read from another start (N matches any base).
pub fn rotation_of(a: &str, b: &str) -> bool {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    if a.len() != b.len() || a.is_empty() {
        return false;
    }
    let n = a.len();
    (0..n).any(|k| (0..n).all(|i| {
        let (x, y) = (a[(i + k) % n], b[i]);
        x == y || x == b'N' || y == b'N'
    }))
}

/// Why repeat length alone cannot classify this locus, if it cannot: a
/// pathogenic motif that is not a rotation of a reference motif (the
/// sequence of the repeat, not only its length, makes it pathogenic), or
/// a DRAGEN repeat unit of another length than STRchive's motif.
pub fn not_by_length(l: &Locus, vcf_unit: &str, ref_count: Option<u32>) -> Option<&'static str> {
    if let (Some(rc), Some(p)) = (ref_count, l.path_min) {
        if rc >= p {
            return Some("reference_in_pathogenic_range");
        }
    }
    let (r, p) = (motif_set(&l.ref_motifs), motif_set(&l.path_motifs));
    if !p.is_empty() && !r.is_empty() && p.iter().any(|pm| !r.iter().any(|rm| rotation_of(pm, rm))) {
        return Some("motif_dependent");
    }
    if let Ok(n) = l.motif_len.parse::<usize>() {
        let u = vcf_unit.trim();
        if !u.is_empty() && u != "." && u.len() != n {
            return Some("unit_mismatch");
        }
    }
    None
}

/// normal, intermediate, between_ranges, pathogenic or unclassified.
pub fn allele_status(n: u32, l: &Locus) -> &'static str {
    if let Some(p) = l.path_min {
        if n >= p {
            return "pathogenic";
        }
    }
    if let (Some(lo), Some(hi)) = (l.inter_min, l.inter_max) {
        if n >= lo && n <= hi {
            return "intermediate";
        }
    }
    match (l.benign_max, l.path_min) {
        (Some(b), _) if n <= b => "normal",
        (Some(_), Some(_)) => "between_ranges",
        (None, Some(_)) => "normal",
        _ => "unclassified",
    }
}

/// pathogenic_genotype, one_pathogenic_allele, intermediate, normal or
/// unclassified, under the locus' inheritance and the person's sex.
pub fn genotype_status(statuses: &[&str], inheritance: &str, sex: &str, chrom: &str) -> &'static str {
    let np = statuses.iter().filter(|s| **s == "pathogenic").count();
    let dominant = inheritance.contains("AD") || inheritance.contains("XD");
    let x = chrom.trim_start_matches("chr") == "X";
    let one_x_male = x && sex == "1";
    let enough = if dominant { 1 } else if inheritance.contains("XR") && one_x_male { 1 } else { 2 };
    if np >= enough && np > 0 {
        "pathogenic_genotype"
    } else if np > 0 {
        "one_pathogenic_allele"
    } else if statuses.iter().any(|s| *s == "intermediate" || *s == "between_ranges") {
        "intermediate"
    } else if statuses.iter().all(|s| *s == "normal") && !statuses.is_empty() {
        "normal"
    } else {
        "unclassified"
    }
}

fn find_locus<'a>(loci: &'a [Locus], chrom: &str, s: u64, e: u64, repid: &str) -> Option<&'a Locus> {
    let tol = 20;
    let mut best: Option<(&Locus, i64)> = None;
    for l in loci {
        if l.chrom.trim_start_matches("chr") != chrom.trim_start_matches("chr") {
            continue;
        }
        let ov = (e.min(l.stop + tol) as i64) - (s.max(l.start.saturating_sub(tol)) as i64);
        if ov < 0 {
            continue;
        }
        let bonus = if !repid.is_empty() && (l.gene.eq_ignore_ascii_case(repid) || l.id.ends_with(repid)) { 1_000_000 } else { 0 };
        let score = ov + bonus;
        if best.map_or(true, |(_, b)| score > b) {
            best = Some((l, score));
        }
    }
    best.map(|x| x.0)
}

pub fn run(a: Args) -> Res<()> {
    let ped = Ped::read(&a.ped)?;
    let loci = load(&a.strchive)?;
    let mut vcf = Vcf::open(&a.vcf)?;
    let col: HashMap<String, usize> = vcf.samples.iter().enumerate().map(|(i, s)| (s.clone(), i)).collect();
    let mut out = create(&a.out)?;
    let header = ["locus_id", "repid", "strchive_id", "gene", "inheritance", "family", "proband", "proband_sex",
        "proband_repeat_counts", "proband_allele_status", "proband_genotype_status", "affected_with_pathogenic_genotype",
        "unaffected_with_pathogenic_genotype", "affected_members", "class", "basis"];
    put_str(&mut out, &header)?;
    // family -> (class order, locus, cells), for the per-family tables
    let mut by_family: std::collections::BTreeMap<String, Vec<(u8, String, Vec<String>)>> = Default::default();
    let mut lo = create(&a.out_loci)?;
    put_str(&mut lo, &["locus_id", "repid", "chrom", "pos", "end", "repeat_unit", "strchive_id", "gene", "inheritance",
        "benign_max", "intermediate_min", "intermediate_max", "pathogenic_min", "people_pathogenic_genotype",
        "people_intermediate", "people_called"])?;
    let mut tally: HashMap<String, u64> = HashMap::new();
    let (mut read, mut matched) = (0u64, 0u64);
    let mut seen: HashSet<(String, u64, String)> = HashSet::new();
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        read += 1;
        let repid = r.info("REPID").unwrap_or("").to_string();
        if !seen.insert((r.chrom().to_string(), r.pos(), repid.clone())) {
            return Err(format!("record {} of the repeat VCF: its locus has an earlier record; merge the people into one record per locus (bcftools merge -m all)", read));
        }
        let lid = if r.raw_id() == "." || r.raw_id().is_empty() { repid.clone() } else { r.raw_id().to_string() };
        let Some(l) = find_locus(&loci, r.chrom(), r.pos(), r.end(), &repid) else {
            *tally.entry("loci_without_strchive_match".into()).or_default() += 1;
            put(&mut lo, &[lid, repid, r.chrom().into(), r.pos().to_string(), r.end().to_string(),
                r.info("RU").unwrap_or(".").into(), ".".into(), ".".into(), ".".into(), ".".into(), ".".into(),
                ".".into(), ".".into(), ".".into(), ".".into(), ".".into()])?;
            continue;
        };
        matched += 1;
        let ref_count = r.info("REF").and_then(|v| v.parse::<f64>().ok()).map(|v| v as u32);
        if let Some(why) = not_by_length(l, r.info("RU").unwrap_or("."), ref_count) {
            *tally.entry(format!("loci_not_assessed:{}", why)).or_default() += 1;
            put(&mut lo, &[lid, repid, r.chrom().into(), r.pos().to_string(), r.end().to_string(),
                r.info("RU").unwrap_or(".").into(), l.id.clone(), l.gene.clone(), l.inheritance.clone(),
                why.into(), ".".into(), ".".into(), ".".into(), ".".into(), ".".into(), ".".into()])?;
            continue;
        }
        let ri = r.format_index("REPCN");
        let fti = r.format_index("TP_FILTER").or_else(|| r.format_index("FT"));
        let failed = |i: usize| fti.and_then(|k| r.sample_value(i, k)).is_some_and(|v| !matches!(v, "" | "." | "PASS"));
        let n_failed = (0..vcf.samples.len()).filter(|i| failed(*i)).count() as u64;
        if n_failed > 0 {
            *tally.entry("calls_failed_their_filter_read_as_missing".into()).or_default() += n_failed;
        }
        let counts_of = |i: usize| -> Vec<u32> {
            if failed(i) {
                return Vec::new();
            }
            ri.and_then(|k| r.sample_value(i, k))
                .map(|v| v.split(|c| c == '/' || c == '|').filter_map(|x| x.parse().ok()).collect())
                .unwrap_or_default()
        };
        let sex = |id: &str| ped.person(id).map(|p| p.sex.clone()).unwrap_or_default();
        let gstat = |i: usize, id: &str| -> (&'static str, Vec<u32>, Vec<&'static str>) {
            let c = counts_of(i);
            let st: Vec<&'static str> = c.iter().map(|n| allele_status(*n, l)).collect();
            (if c.is_empty() { "no_call" } else { genotype_status(&st, &l.inheritance, &sex(id), r.chrom()) }, c, st)
        };
        let (mut n_path, mut n_int, mut n_called) = (0u64, 0u64, 0u64);
        for (s, i) in &col {
            let (g, c, _) = gstat(*i, s);
            if !c.is_empty() { n_called += 1; }
            if g == "pathogenic_genotype" { n_path += 1; }
            if g == "intermediate" { n_int += 1; }
        }
        put(&mut lo, &[lid.clone(), repid.clone(), r.chrom().into(), r.pos().to_string(), r.end().to_string(),
            r.info("RU").unwrap_or(".").into(), l.id.clone(), l.gene.clone(), l.inheritance.clone(),
            l.benign_max.map_or(".".into(), |v| v.to_string()), l.inter_min.map_or(".".into(), |v| v.to_string()),
            l.inter_max.map_or(".".into(), |v| v.to_string()), l.path_min.map_or(".".into(), |v| v.to_string()),
            n_path.to_string(), n_int.to_string(), n_called.to_string()])?;
        let fams_with_path = ped.families.iter().filter(|fam| {
            ped.members(fam).iter().any(|p| col.get(&p.id).map_or(false, |i| gstat(*i, &p.id).0 == "pathogenic_genotype"))
        }).count();
        let recurrent = fams_with_path > a.max_cohort_families;
        if recurrent {
            *tally.entry("loci_recurrent_in_cohort".into()).or_default() += 1;
        }
        for fam in &ped.families {
            let members: Vec<_> = ped.members(fam).into_iter().filter(|p| col.contains_key(&p.id)).collect();
            let Some(pb) = ped.proband(fam) else { continue };
            let Some(&pi) = col.get(&pb.id) else { continue };
            let affected: Vec<_> = members.iter().filter(|p| p.phenotype == "2").collect();
            let flagged = affected.iter().any(|p| {
                let g = gstat(col[&p.id], &p.id).0;
                matches!(g, "pathogenic_genotype" | "one_pathogenic_allele" | "intermediate")
            });
            if !flagged {
                continue;
            }
            let (pg, pc, ps) = gstat(pi, &pb.id);
            let aff_path = affected.iter().filter(|p| gstat(col[&p.id], &p.id).0 == "pathogenic_genotype").count();
            let unaff_path = members.iter().filter(|p| p.phenotype == "1" && gstat(col[&p.id], &p.id).0 == "pathogenic_genotype").count();
            let (cls, why) = match pg {
                "pathogenic_genotype" if recurrent => ("Uncertain significance", "pathogenic-range genotype in more unrelated families of this cohort than the limit: likely a range or counting mismatch"),
                "pathogenic_genotype" if unaff_path == 0 => ("Pathogenic", "proband genotype in the STRchive pathogenic range for the locus' inheritance; no unaffected member has it"),
                "pathogenic_genotype" => ("Uncertain significance", "pathogenic-range genotype also in an unaffected member"),
                "one_pathogenic_allele" => ("Uncertain significance", "one pathogenic-range allele at a recessive locus"),
                "intermediate" => ("Uncertain significance", "intermediate or between-ranges repeat size"),
                "normal" => ("Benign", "proband in the normal range; another affected member is not"),
                _ => ("Uncertain significance", "repeat size not classified by STRchive ranges"),
            };
            *tally.entry(format!("class:{}", cls)).or_default() += 1;
            let cells = vec![lid.clone(), repid.clone(), l.id.clone(), l.gene.clone(), l.inheritance.clone(), fam.clone(),
                pb.id.clone(), pb.sex.clone(), pc.iter().map(|n| n.to_string()).collect::<Vec<_>>().join("/"),
                ps.join("/"), pg.into(), aff_path.to_string(), unaff_path.to_string(), affected.len().to_string(),
                cls.into(), why.into()];
            put(&mut out, &cells)?;
            if a.per_family_dir.is_some() {
                by_family.entry(fam.clone()).or_default().push((crate::rank::class_order(cls), lid.clone(), cells));
            }
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    lo.flush().map_err(|e| e.to_string())?;
    if let Some(dir) = &a.per_family_dir {
        let sorted: std::collections::BTreeMap<String, Vec<Vec<String>>> = by_family.into_iter().map(|(f, mut rows)| {
            rows.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.cmp(&y.1)));
            (f, rows.into_iter().map(|r| r.2).collect())
        }).collect();
        let n = crate::rank::write_family_tables(dir, "TR", &header, &sorted)?;
        tally.insert("per_family_tables".to_string(), n);
    }
    let mut v: Vec<_> = tally.into_iter().map(|(k, n)| (k, n.to_string())).collect();
    v.sort();
    v.insert(0, ("loci_read".into(), read.to_string()));
    v.insert(1, ("loci_matched_to_strchive".into(), matched.to_string()));
    v.insert(2, ("strchive_loci".into(), loci.len().to_string()));
    write_counts(&a.counts, &v)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn locus(inh: &str) -> Locus {
        Locus { id: "X_GENE".into(), gene: "GENE".into(), chrom: "chr4".into(), start: 100, stop: 160,
            motif_len: "3".into(), benign_max: Some(26), inter_min: Some(27), inter_max: Some(35),
            path_min: Some(36), inheritance: inh.into(), disease: "d".into(),
            ref_motifs: "CAG".into(), path_motifs: "CAG".into() }
    }
    #[test]
    fn ranges_and_modes() {
        let l = locus("AD");
        assert_eq!(allele_status(20, &l), "normal");
        assert_eq!(allele_status(30, &l), "intermediate");
        assert_eq!(allele_status(40, &l), "pathogenic");
        assert_eq!(genotype_status(&["normal", "pathogenic"], "AD", "2", "chr4"), "pathogenic_genotype");
        assert_eq!(genotype_status(&["normal", "pathogenic"], "AR", "2", "chr4"), "one_pathogenic_allele");
        assert_eq!(genotype_status(&["pathogenic"], "XR", "1", "chrX"), "pathogenic_genotype");
        assert_eq!(genotype_status(&["normal", "intermediate"], "AR", "2", "chr4"), "intermediate");
        let mut gap = locus("AD");
        gap.inter_min = None;
        gap.inter_max = None;
        assert_eq!(allele_status(30, &gap), "between_ranges");
        assert_eq!(not_by_length(&l, "CAG", Some(17)), None);
        assert_eq!(not_by_length(&l, "CAGG", None), Some("unit_mismatch"));
        assert_eq!(not_by_length(&l, "CAG", Some(40)), Some("reference_in_pathogenic_range"));
        let mut rfc = locus("AR");
        rfc.ref_motifs = "AAAAG".into();
        rfc.path_motifs = "AAGGG,ACAGG".into();
        assert_eq!(not_by_length(&rfc, "AAAAG", None), Some("motif_dependent"));
        assert!(rotation_of("GCN", "NGC") && rotation_of("GAA", "AAG") && rotation_of("GGCCCC", "CCCCGG"));
        assert!(!rotation_of("TTTTA", "TTTCA") && !rotation_of("TTTC", "CT"));
        let mut ala = locus("AD");
        ala.ref_motifs = "GCN".into();
        ala.path_motifs = "NGC".into();
        ala.motif_len = "3".into();
        assert_eq!(not_by_length(&ala, "GCN", None), None);
    }
}
