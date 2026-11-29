//! history_matcher: matches pipeline records to classified public
//! variants (history entries), by effect or by allele. See README.md.

mod allele;
mod clinvar;
mod effect;
mod largevcf;
mod protein;
mod table;

use clap::{Parser, Subcommand};
use std::process::ExitCode;

#[derive(Parser)]
#[command(name = "history_matcher", version, about)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Build the effect cache from PriVA's VEP-annotated ClinVar VCF files
    EffectCache {
        /// VEP-annotated ClinVar VCF files (CSQ with the NMD plugin field)
        #[arg(long, required = true, num_args = 1..)]
        vcf: Vec<String>,
        /// Keep only these transcripts (one ID per line; version ignored)
        #[arg(long)]
        transcripts: Option<String>,
        /// Classification groups to keep ("all": every classification)
        #[arg(long, value_delimiter = ',', default_value = "all")]
        groups: Vec<String>,
        /// Release label written into every row (e.g. ClinVar_20261019)
        #[arg(long)]
        release: String,
        #[arg(long)]
        out: String,
        #[arg(long)]
        counts: String,
    },
    /// Write the ClinVar records missing from ClinVar's VCF (large SVs and
    /// copy-number records) as a VCF for nmd_projector
    LargeRecordsVcf {
        /// ClinVar variant_summary table
        #[arg(long)]
        summary: String,
        /// ClinVar VCF whose record numbers (ID column) are left out
        #[arg(long)]
        exclude_vcf: String,
        /// Reference FASTA (plain text, with its .fai index)
        #[arg(long)]
        fasta: String,
        /// Smallest size kept for deletions, duplications and inversions
        #[arg(long, default_value_t = 50)]
        min_size: i64,
        #[arg(long)]
        out: String,
        #[arg(long)]
        counts: String,
    },
    /// Build effect-cache rows from nmd_projector tables of ClinVar records
    ProjectedEffectCache {
        /// nmd_projector tables (variant_id = ClinVar record number)
        #[arg(long, required = true, num_args = 1..)]
        nmd_table: Vec<String>,
        /// Allele cache: classification group and stars per record number
        #[arg(long)]
        allele_cache: String,
        #[arg(long)]
        transcripts: Option<String>,
        #[arg(long, value_delimiter = ',', default_value = "all")]
        groups: Vec<String>,
        /// Label added to the release column (e.g. nmd_projector_0.4.0)
        #[arg(long)]
        label: String,
        #[arg(long)]
        out: String,
        #[arg(long)]
        counts: String,
    },
    /// Match concept-table rows to effect-cache entries (matching by impact)
    MatchEffect {
        #[arg(long)]
        concepts: String,
        /// One or more effect caches
        #[arg(long, required = true, num_args = 1..)]
        cache: Vec<String>,
        /// Classification groups to use (default: every group in the cache)
        #[arg(long, value_delimiter = ',')]
        groups: Vec<String>,
        #[arg(long)]
        out: String,
        #[arg(long)]
        summary: String,
        #[arg(long)]
        counts: String,
    },
    /// Build the allele cache from ClinVar's variant_summary table, and
    /// optionally DGAP breakpoints with their ClinVar classifications
    AlleleCache {
        #[arg(long)]
        summary: String,
        /// DGAP breakpoints: dbVar study nstd133 GVF (GRCh38)
        #[arg(long, requires = "clinvar_submissions")]
        dgap_gvf: Option<String>,
        /// ClinVar submission_summary table (classifications of the DGAP cases)
        #[arg(long, requires = "dgap_gvf")]
        clinvar_submissions: Option<String>,
        /// Release label of the DGAP file
        #[arg(long, default_value = "dbVar_nstd133")]
        dgap_release: String,
        /// Smallest size kept for deletions, duplications, insertions,
        /// indels and inversions
        #[arg(long, default_value_t = 50)]
        min_size: i64,
        #[arg(long)]
        release: String,
        #[arg(long)]
        out: String,
        #[arg(long)]
        counts: String,
    },
    /// For PS1 and PM5 of SV rows (0.2.0): the confident pathogenic large
    /// ClinVar records with nmd_projector's protein change, in the columns of
    /// PriVA's PM5 index
    ProteinChangeCache {
        /// nmd_projector tables (0.10.0 or later) of the large ClinVar records
        #[arg(long, required = true, num_args = 1..)]
        nmd_table: Vec<String>,
        /// ClinVar variant_summary table (classification and review status)
        #[arg(long)]
        summary: String,
        /// Keep only these transcripts (one ID per line; version ignored)
        #[arg(long)]
        transcripts: Option<String>,
        #[arg(long)]
        out: String,
        #[arg(long)]
        counts: String,
    },
    /// Match Nirvana reader records to allele-cache entries (matching by allele)
    MatchAllele {
        #[arg(long)]
        records: String,
        #[arg(long)]
        cache: String,
        #[arg(long, value_delimiter = ',')]
        groups: Vec<String>,
        /// Revised TruVari --min-overlap: shared length / longer interval
        #[arg(long, default_value_t = 0.8)]
        min_overlap: f64,
        /// Revised TruVari --min-size-similarity: shorter / longer
        #[arg(long, default_value_t = 0.95)]
        min_size_similarity: f64,
        /// Revised TruVari --insertion-distance
        #[arg(long, default_value_t = 500)]
        insertion_distance: i64,
        /// Revised TruVari --junction-distance (window on each side)
        #[arg(long, default_value_t = 100)]
        junction_distance: i64,
        /// Mutual overlap for "same event" (history only)
        #[arg(long, default_value_t = 0.5)]
        same_event_overlap: f64,
        /// Share for the "inside" relations (history only)
        #[arg(long, default_value_t = 0.999)]
        contained: f64,
        /// Records below this size are small variants and are skipped
        #[arg(long, default_value_t = 50)]
        min_size: i64,
        #[arg(long)]
        out: String,
        #[arg(long)]
        summary: String,
        #[arg(long)]
        counts: String,
    },
}

fn run(cli: Cli) -> Result<(), String> {
    match cli.command {
        Command::EffectCache { vcf, transcripts, groups, release, out, counts } => {
            effect::build_cache(&effect::CacheArgs {
                vcfs: &vcf,
                transcripts: transcripts.as_deref(),
                groups: &groups,
                release: &release,
                out: &out,
                counts: &counts,
            })
        }
        Command::LargeRecordsVcf { summary, exclude_vcf, fasta, min_size, out, counts } => {
            largevcf::build(&largevcf::Args {
                summary: &summary,
                exclude_vcf: &exclude_vcf,
                fasta: &fasta,
                min_size,
                out: &out,
                counts: &counts,
            })
        }
        Command::ProjectedEffectCache { nmd_table, allele_cache, transcripts, groups, label, out, counts } => {
            effect::build_projected_cache(&effect::ProjectedArgs {
                tables: &nmd_table,
                allele_cache: &allele_cache,
                transcripts: transcripts.as_deref(),
                groups: &groups,
                label: &label,
                out: &out,
                counts: &counts,
            })
        }
        Command::ProteinChangeCache { nmd_table, summary, transcripts, out, counts } => {
            protein::build(&protein::Args {
                tables: &nmd_table,
                summary: &summary,
                transcripts: transcripts.as_deref(),
                out: &out,
                counts: &counts,
            })
        }
        Command::MatchEffect { concepts, cache, groups, out, summary, counts } => {
            effect::match_effects(&effect::MatchArgs {
                concepts: &concepts,
                caches: &cache,
                groups: &groups,
                out: &out,
                summary: &summary,
                counts: &counts,
            })
        }
        Command::AlleleCache {
            summary, dgap_gvf, clinvar_submissions, dgap_release, min_size, release, out, counts,
        } => {
            allele::build_cache(&allele::CacheArgs {
                summary: &summary,
                dgap_gvf: dgap_gvf.as_deref(),
                submissions: clinvar_submissions.as_deref(),
                dgap_release: &dgap_release,
                min_size,
                release: &release,
                out: &out,
                counts: &counts,
            })
        }
        Command::MatchAllele {
            records, cache, groups, min_overlap, min_size_similarity, insertion_distance,
            junction_distance, same_event_overlap, contained, min_size, out, summary, counts,
        } => allele::match_alleles(&allele::MatchArgs {
            records: &records,
            cache: &cache,
            groups: &groups,
            thresholds: allele::Thresholds {
                min_overlap,
                min_size_similarity,
                insertion_distance,
                junction_distance,
                same_event_overlap,
                contained,
            },
            min_size,
            out: &out,
            summary: &summary,
            counts: &counts,
        }),
    }
}

fn main() -> ExitCode {
    match run(Cli::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("history_matcher: {e}");
            ExitCode::FAILURE
        }
    }
}
