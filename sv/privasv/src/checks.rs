//! Step 1, sample check: the VCF samples must be exactly the people of
//! the pedigree table (user rule, 2026-11-04: exact matching of every
//! sample ID to the pedigree table is mandatory).
use crate::io::{create, put_str, Res};
use crate::ped::Ped;
use crate::vcf::Vcf;
use clap::Args as ClapArgs;
use std::collections::{BTreeSet, HashSet};
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Pedigree table (family, person, father, mother, sex, affected)
    #[arg(long)]
    pub ped: String,
    /// VCF files to check
    #[arg(long, num_args = 1.., required = true)]
    pub vcf: Vec<String>,
    /// Problem table (file, person, problem); empty when all agree
    #[arg(long)]
    pub out: String,
}

pub fn run(a: Args) -> Res<()> {
    let ped = Ped::read(&a.ped)?;
    let people: BTreeSet<&str> = ped.persons.iter().map(|p| p.id.as_str()).collect();
    let mut problems: Vec<(String, String, &str)> = Vec::new();
    if people.len() != ped.persons.len() {
        problems.push((a.ped.clone(), "-".into(), "a person is listed twice in the pedigree"));
    }
    for v in &a.vcf {
        let vcf = Vcf::open(v)?;
        let mut here = HashSet::new();
        for s in &vcf.samples {
            if !here.insert(s.clone()) {
                problems.push((v.clone(), s.clone(), "sample listed twice in the file"));
            }
            if !people.contains(s.as_str()) {
                problems.push((v.clone(), s.clone(), "sample not in the pedigree"));
            }
        }
        for p in &people {
            if !here.contains(*p) {
                problems.push((v.clone(), p.to_string(), "pedigree person missing from the file"));
            }
        }
    }
    let mut w = create(&a.out)?;
    put_str(&mut w, &["file", "person", "problem"])?;
    for (f, p, m) in &problems {
        put_str(&mut w, &[f, p, m])?;
    }
    w.flush().map_err(|e| e.to_string())?;
    eprintln!("checked {} file(s) against {} people: {} problem(s)", a.vcf.len(), people.len(), problems.len());
    if problems.is_empty() {
        Ok(())
    } else {
        Err(format!("{} sample problem(s); the person IDs are in {}", problems.len(), a.out))
    }
}
