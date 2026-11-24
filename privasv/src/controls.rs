//! cohort-controls: how often each record is seen in the cohort's own
//! unaffected people. PriVA's fallback when no control VCF is given
//! (rust/src/pipeline_steps/control.rs, cohort_controls, at dd377a6f): the
//! controls are all people of the pedigree with phenotype 1 that the VCF
//! holds (relatives of patients included, as in PriVA), and the values are
//! what `bcftools +fill-tags -t AC,AN,AF,AC_Hom` writes for them:
//!
//!   control_AN       called alleles
//!   control_AC       alternative alleles among them
//!   control_AF       control_AC / control_AN
//!   control_nhomalt  PriVA copies AC_Hom into this name: the alternative
//!                    alleles that sit in homozygous genotypes, so two per
//!                    homozygous person. Kept as PriVA has it.
//!
//! Two more columns count people, for reading: control_carriers and
//! control_homozygous_people. The VCF should be the one with reference
//! genotypes filled in (reference-fill): a missing genotype adds nothing to
//! control_AN. A carrier call that failed its filter is read as missing,
//! as in the family step (--keep-failed-calls reads it as called).
//!
//! The table feeds PriVA's two uses of the control values: BS2 (sv-class
//! --controls) and the control_common index of the ranking (sv-rank
//! --controls).
use crate::gt::{self, Gt};
use crate::io::{create, put_str, read_ids, write_counts, Res};
use crate::ped::Ped;
use crate::text::Tally;
use crate::vcf::{Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::HashSet;
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Cohort VCF with genotypes (after reference-fill)
    #[arg(long)]
    pub vcf: String,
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

/// The genotype text of every sample of a record; a carrier call that
/// failed its filter (FORMAT TP_FILTER, else FT, else the record's FILTER)
/// becomes "." unless `keep_failed`. Without GT every cell is ".".
pub fn calls<'a>(r: &Rec<'a>, samples: usize, keep_failed: bool) -> Vec<&'a str> {
    let Some(gi) = r.format_index("GT") else { return vec!["."; samples] };
    let fti = r.format_index("TP_FILTER").or_else(|| r.format_index("FT"));
    let record_pass = matches!(r.f[6], "PASS" | ".");
    (0..samples)
        .map(|i| {
            let text = r.sample_value(i, gi).unwrap_or(".");
            if keep_failed || !gt::carrier(&gt::parse(text)) {
                return text;
            }
            let pass = match fti.and_then(|k| r.sample_value(i, k)) {
                Some(v) if !v.is_empty() && v != "." => v == "PASS",
                _ => record_pass,
            };
            if pass { text } else { "." }
        })
        .collect()
}

/// AN, AC, AC_Hom, carriers, homozygous people of the given genotypes, as
/// bcftools +fill-tags counts them.
pub fn tags(gts: &[Option<Gt>]) -> (u64, u64, u64, u64, u64) {
    let (mut an, mut ac, mut ac_hom, mut carriers, mut homs) = (0u64, 0u64, 0u64, 0u64, 0u64);
    for g in gts.iter().flatten() {
        let called: Vec<u32> = g.iter().flatten().copied().collect();
        an += called.len() as u64;
        let alt = called.iter().filter(|a| **a >= 1).count() as u64;
        ac += alt;
        carriers += (alt > 0) as u64;
        // homozygous: two or more alleles, all called, all the same alternative allele
        if g.len() >= 2 && called.len() == g.len() && called[0] >= 1 && called.iter().all(|a| *a == called[0]) {
            ac_hom += alt;
            homs += 1;
        }
    }
    (an, ac, ac_hom, carriers, homs)
}

pub fn run(a: Args) -> Res<()> {
    let ped = Ped::read(&a.ped)?;
    let keep: Option<HashSet<String>> = match &a.keep_ids { Some(p) => Some(read_ids(p)?), None => None };
    let mut vcf = Vcf::open(&a.vcf)?;
    let controls: Vec<usize> = (0..vcf.samples.len())
        .filter(|i| ped.person(&vcf.samples[*i]).is_some_and(|p| p.phenotype == "1"))
        .collect();
    let mut out = create(&a.out)?;
    put_str(&mut out, &["variant_id", "controls_in_vcf", "control_AC", "control_AN", "control_AF", "control_nhomalt",
        "control_carriers", "control_homozygous_people"])?;
    let mut counts = Tally::default();
    for name in ["records", "records_with_a_control_carrier", "records_with_a_homozygous_control",
        "records_without_a_called_control"] {
        counts.add(name, 0);
    }
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        let id = r.id();
        if keep.as_ref().is_some_and(|k| !k.contains(&id)) {
            continue;
        }
        let cells = calls(&r, vcf.samples.len(), a.keep_failed_calls);
        let gts: Vec<Option<Gt>> = controls.iter().map(|i| gt::parse(cells[*i])).collect();
        let (an, ac, ac_hom, carriers, homs) = tags(&gts);
        let af = if an > 0 { format!("{:.6}", ac as f64 / an as f64) } else { ".".to_string() };
        put_str(&mut out, &[&id, &controls.len().to_string(), &ac.to_string(), &an.to_string(), &af, &ac_hom.to_string(),
            &carriers.to_string(), &homs.to_string()])?;
        counts.add("records", 1);
        counts.add("records_with_a_control_carrier", (carriers > 0) as u64);
        counts.add("records_with_a_homozygous_control", (homs > 0) as u64);
        counts.add("records_without_a_called_control", (an == 0) as u64);
    }
    out.flush().map_err(|e| e.to_string())?;
    let mut rows = vec![("people_in_vcf".to_string(), vcf.samples.len().to_string()),
        ("controls_in_vcf".to_string(), controls.len().to_string())];
    rows.extend(counts.rows());
    write_counts(&a.counts, &rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn control_counts() {
        let dir = std::env::temp_dir().join(format!("privasv_controls_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_string_lossy().into_owned();
        // child affected; mother, father and an unrelated person unaffected
        fs::write(f("ped"), "F1 child father mother 1 2\nF1 father 0 0 1 1\nF1 mother 0 0 2 1\nF2 other 0 0 2 1\n").unwrap();
        fs::write(f("in.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tfather\tmother\tother\n\
            chr1\t100\tA\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT:FT\t0/1:PASS\t0/1:PASS\t0/0:.\t1/1:PASS\n\
            chr1\t300\tB\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=400\tGT:FT\t0/1:PASS\t./.:.\t0/1:MinQUAL\t0/0:.\n\
            chrX\t500\tC\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=600\tGT:FT\t1:PASS\t1:PASS\t0/1:PASS\t./.:.\n").unwrap();
        run(Args { vcf: f("in.vcf"), ped: f("ped"), keep_ids: None, keep_failed_calls: false, out: f("out.tsv"),
            counts: f("counts.tsv") }).unwrap();
        let out = fs::read_to_string(f("out.tsv")).unwrap();
        let row = |id: &str| out.lines().find(|l| l.starts_with(&format!("{}\t", id))).unwrap().to_string();
        // A: father 0/1, mother 0/0, other 1/1: 3 of 6 alleles, 2 in a homozygous genotype
        assert_eq!(row("A"), "A\t3\t3\t6\t0.500000\t2\t2\t1");
        // B: father missing, the mother's failed call read as missing, other 0/0
        assert_eq!(row("B"), "B\t3\t0\t2\t0.000000\t0\t0\t0");
        // C: father hemizygous (one allele, not AC_Hom), mother 0/1, other missing
        assert_eq!(row("C"), "C\t3\t2\t3\t0.666667\t0\t2\t0");
        let counts = fs::read_to_string(f("counts.tsv")).unwrap();
        for line in ["controls_in_vcf\t3", "records\t3", "records_with_a_control_carrier\t2",
            "records_with_a_homozygous_control\t1"] {
            assert!(counts.lines().any(|l| l == line), "{} not in\n{}", line, counts);
        }
        fs::remove_dir_all(&dir).unwrap();
    }
}
