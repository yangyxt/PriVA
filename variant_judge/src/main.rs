//! variant_judge: the family, frequency and class steps of the TruPath
//! SV, CNV and TR workflows (PriVA-SV). One subcommand per
//! Nextflow task; every subcommand writes a table and a count file.
mod checks;
mod cnv;
mod coding;
mod family;
mod frequency;
mod gt;
mod io;
mod ped;
mod sites;
mod stix_check;
mod sv;
mod tr;
mod vcf;

use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "variant_judge", version, about = "Sample checks, filters and class rules of the TruPath SV, CNV and TR workflows")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Check that VCF samples are exactly the pedigree's people
    CheckSamples(checks::Args),
    /// Filter A: records overlapping a protein-coding transcript, or with pathogenic history
    CodingFilter(coding::Args),
    /// Filter B (PriVA's pedigree filter) and family evidence
    Family(family::Args),
    /// Frequency evidence (STIX, gnomAD-SV, cohort) and the frequency filter
    Frequency(frequency::Args),
    /// Sites-only VCF of kept records, for STIX or AnnotSV
    Sites(sites::Args),
    /// Criteria and class of SV records by PriVA's rules
    SvClass(sv::Args),
    /// ClinGen 2020 points and class of CNV records
    CnvClass(cnv::Args),
    /// Repeat sizes against STRchive ranges, and class
    TrClass(tr::Args),
    /// STIX evidence against a truth call set, per read threshold
    StixCheck(stix_check::Args),
}

fn main() {
    let r = match Cli::parse().cmd {
        Cmd::CheckSamples(a) => checks::run(a),
        Cmd::CodingFilter(a) => coding::run(a),
        Cmd::Family(a) => family::run(a),
        Cmd::Frequency(a) => frequency::run(a),
        Cmd::Sites(a) => sites::run(a),
        Cmd::SvClass(a) => sv::run(a),
        Cmd::CnvClass(a) => cnv::run(a),
        Cmd::TrClass(a) => tr::run(a),
        Cmd::StixCheck(a) => stix_check::run(a),
    };
    if let Err(e) = r {
        eprintln!("variant_judge: {}", e);
        std::process::exit(1);
    }
}
