//! privasv: the steps of the TruPath SV, CNV and TR workflows
//! (PriVA-SV): the Nirvana reader, the concept tables, the filters, the
//! criteria and the classes. One subcommand per Nextflow task.
mod annotsv;
mod checks;
mod clinvar;
mod cnv;
mod coding;
mod controls;
mod criteria;
mod domain_function;
mod domains;
mod evidence;
mod expression;
mod family;
mod frequency;
mod gate;
mod gnomad;
mod gt;
mod gtf;
mod io;
mod join;
mod lists;
mod nirvana;
mod ped;
mod phase;
mod population;
mod pp1;
mod priva_cache;
mod query;
mod rank;
mod reference;
mod sites;
mod spans;
mod stix_check;
mod stix_merge;
mod stix_run;
mod sv;
mod tables;
mod text;
mod tr;
mod vcf;
mod vep_check;

use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "privasv", version, about = "Steps of the TruPath SV, CNV and TR workflows")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// MANE Select and protein-coding transcripts of an annotation
    TranscriptLists(lists::Args),
    /// Nirvana JSON to the records, rows and genes tables
    NirvanaReader(nirvana::Args),
    /// Index of a block-compressed Nirvana JSON: where each record's line starts
    NirvanaIndex(query::IndexArgs),
    /// Any values of a Nirvana JSON as a table, named by their paths
    NirvanaQuery(query::QueryArgs),
    /// PriVA's ranking of the classed SV records per family, and the candidate shortlist
    SvRank(rank::Args),
    /// PS3, BS3, PP5 and BP6 of SV records from the ClinVar entries of the Nirvana JSON
    ClinvarCriteria(clinvar::Args),
    /// The listed records of a VCF, with their genotypes
    KeepRecords(reference::KeepArgs),
    /// One person's gVCF depth at the breakpoints of the given records
    BreakpointDepth(reference::DepthArgs),
    /// Missing genotypes set to reference where the depth tables allow it
    ReferenceFill(reference::FillArgs),
    /// The --fields a workflow step gives to nirvana-query
    NirvanaFields(query::FieldsArgs),
    /// Protein domain spans from Ensembl core tables
    DomainSpans(spans::Args),
    /// PriVA's second check: which domains are functional
    DomainFunction(domain_function::Args),
    /// PriVA's intolerant domains as plain text
    PrivaIntolerantList(priva_cache::ListArgs),
    /// Exon table from PriVA's ClinVar exon cache
    PrivaClinvarExons(priva_cache::ExonArgs),
    /// Transcripts with a qualifying record in one of PriVA's ClinVar caches
    PrivaClinvarTranscripts(priva_cache::TranscriptArgs),
    /// Gene gate of PVS1, one row per transcript
    GeneGate(gate::Args),
    /// Inheritance flags per gene from PriVA's condition cache
    GeneInheritance(tables::Args),
    /// STRchive's loci as a table
    StrchiveTable(tables::Args),
    /// Lost stretch of each nmd_projector row against the domain spans
    DomainLookup(domains::Args),
    /// pext over the coding bases each nmd_projector row affects
    ExpressionLookup(expression::Args),
    /// Concept columns joined, one row per record and transcript
    JoinConcepts(join::Args),
    /// PVS1, PM4 and BP3 from the concept table, by PriVA's rules
    AcmgCriteria(criteria::Args),
    /// Check that VCF samples are exactly the pedigree's people
    CheckSamples(checks::Args),
    /// Filter A: records overlapping a protein-coding transcript, or with pathogenic history
    CodingFilter(coding::Args),
    /// Filter B (PriVA's pedigree filter) and family evidence
    Family(family::Args),
    /// The population filter: records the population databases call common
    /// (AnnotSV and Nirvana), judged before STIX
    PopulationFilter(population::Args),
    /// Frequency evidence (STIX, gnomAD-SV, cohort) and the frequency filter
    Frequency(frequency::Args),
    /// gnomAD-SV sites as AnnotSV user files, one per SV type
    GnomadSvFiles(gnomad::Args),
    /// The Nirvana reader's record table as a sites-only VCF for AnnotSV
    AnnotsvInput(annotsv::InputArgs),
    /// AnnotSV's scoring, history and population columns, one row per record
    AnnotsvCollect(annotsv::CollectArgs),
    /// STIX on a sites VCF, several processes at once
    StixRun(stix_run::Args),
    /// One STIX VCF from the STIX VCFs of the parts of a sample set
    StixMerge(stix_merge::Args),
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
    /// PriVA's control counts of each record from the cohort's unaffected people
    CohortControls(controls::Args),
    /// PriVA's co-segregation counts of each record over a multi-family VCF (for PP1)
    Pp1Segregation(pp1::Args),
    /// Cis or trans with a pathogenic variant of the same gene, per record and family (for BP2 and PM3)
    SvPhase(phase::Args),
    /// PM1 regions (hotspots, constrained regions) from PriVA's cache, as a table
    PrivaPm1Regions(priva_cache::Pm1Args),
    /// VEP's exons, protein position and effect of each record against nmd_projector's
    VepCheck(vep_check::Args),
}

fn main() {
    let r = match Cli::parse().cmd {
        Cmd::TranscriptLists(a) => lists::run(a),
        Cmd::NirvanaReader(a) => nirvana::run(a),
        Cmd::NirvanaIndex(a) => query::index(a),
        Cmd::NirvanaQuery(a) => query::query(a),
        Cmd::NirvanaFields(a) => query::fields(a),
        Cmd::ClinvarCriteria(a) => clinvar::run(a),
        Cmd::SvRank(a) => rank::run(a),
        Cmd::KeepRecords(a) => reference::keep(a),
        Cmd::BreakpointDepth(a) => reference::depth(a),
        Cmd::ReferenceFill(a) => reference::fill(a),
        Cmd::DomainSpans(a) => spans::run(a),
        Cmd::DomainFunction(a) => domain_function::run(a),
        Cmd::PrivaIntolerantList(a) => priva_cache::intolerant_list(a),
        Cmd::PrivaClinvarExons(a) => priva_cache::clinvar_exons(a),
        Cmd::PrivaClinvarTranscripts(a) => priva_cache::clinvar_transcripts(a),
        Cmd::GeneGate(a) => gate::run(a),
        Cmd::GeneInheritance(a) => tables::gene_inheritance(a),
        Cmd::StrchiveTable(a) => tables::strchive(a),
        Cmd::DomainLookup(a) => domains::run(a),
        Cmd::ExpressionLookup(a) => expression::run(a),
        Cmd::JoinConcepts(a) => join::run(a),
        Cmd::AcmgCriteria(a) => criteria::run(a),
        Cmd::CheckSamples(a) => checks::run(a),
        Cmd::CodingFilter(a) => coding::run(a),
        Cmd::Family(a) => family::run(a),
        Cmd::PopulationFilter(a) => population::run(a),
        Cmd::Frequency(a) => frequency::run(a),
        Cmd::GnomadSvFiles(a) => gnomad::run(a),
        Cmd::AnnotsvInput(a) => annotsv::input(a),
        Cmd::AnnotsvCollect(a) => annotsv::collect(a),
        Cmd::StixRun(a) => stix_run::run(a),
        Cmd::StixMerge(a) => stix_merge::run(a),
        Cmd::Sites(a) => sites::run(a),
        Cmd::SvClass(a) => sv::run(a),
        Cmd::CnvClass(a) => cnv::run(a),
        Cmd::TrClass(a) => tr::run(a),
        Cmd::StixCheck(a) => stix_check::run(a),
        Cmd::CohortControls(a) => controls::run(a),
        Cmd::Pp1Segregation(a) => pp1::run(a),
        Cmd::SvPhase(a) => phase::run(a),
        Cmd::PrivaPm1Regions(a) => priva_cache::pm1_regions(a),
        Cmd::VepCheck(a) => vep_check::run(a),
    };
    if let Err(e) = r {
        eprintln!("privasv: {}", e);
        std::process::exit(1);
    }
}
