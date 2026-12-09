//! Source-mapped PriVA modules; production remains on the reference backend.
pub mod acmg_consequence;
pub mod acmg_scoring;
mod acmg_step;
pub mod acmg_variant_mechanism;
mod alpha_annotation_base;
mod alpha_domain;
mod alphamissense_cache;
mod alphamissense_vcf;
pub mod annotation_hub;
mod biomart;
mod builder_error;
mod builder_identity;
mod builder_table;
mod cache_convert;
mod cache_install;
mod cache_resources;
pub mod cadd_hub;
mod cadd_prescore;
mod cds_fasta;
mod cli;
mod clingen_map_builder;
mod clinvar_aa_splice_builder;
mod clinvar_contract;
mod clinvar_exon_af_builder;
mod clinvar_gene_af_builder;
mod clinvar_gene_refresh;
mod clinvar_gene_stat_builder;
pub mod combine_annotations;
mod config_text;
mod conservation_resource;
mod das_input_continuity;
mod das_install_state;
mod exon_af_stats;
#[allow(dead_code)] // PM1 producer integration follows exact float64 comparison.
mod fdr;
mod gnomad_cache;
mod gofcards_clinvar_injection;
mod gofcards_exact_gof;
mod hpo_gene_ranking;
mod install_task;
mod installer_config_paths;
mod mapped_artifact_publish;
mod nextflow_task;
mod pipeline_steps;
// Qualified before the opt-in DAS procedures consume this exact random stream.
#[allow(dead_code)]
mod numpy_rng;
// Qualified independently before the opt-in DAS producer is connected.
#[allow(dead_code)]
mod ks_greater;
// These numerical procedures are qualified before any DAS caller is enabled.
#[allow(dead_code)]
mod das_sampling;
// Candidate classification is validated before the full DAS builder is enabled.
mod das_assembly;
mod das_benign;
mod das_benign_shards;
#[allow(dead_code)] // Coldspot procedures await the complete opt-in DAS builder.
mod das_coldspot;
mod das_coldspot_filter;
mod das_coldspot_table;
#[allow(dead_code)] // Common-AF procedures await the complete opt-in DAS builder.
mod das_common;
mod das_domain;
#[allow(dead_code)] // Retained exon ordering is qualified before DAS consumes it.
mod das_exon_pickle;
mod das_integer_ratio;
#[allow(dead_code)] // Reference/Family procedures await the complete opt-in DAS builder.
mod das_reference;
#[allow(dead_code)]
mod das_rescue;
#[allow(dead_code)] // Qualified task ordering precedes full DAS execution.
mod das_rescue_plan;
#[allow(dead_code)]
mod dip_stat;
#[allow(dead_code)] // Shared installer primitive; callers switch after their own parity tests.
mod file_lock;
pub mod gene_condition_hub;
mod gene_mechanism_builder;
mod gene_nonlof_mechanism;
mod gzip_writer;
mod hpo_assertions;
mod hpo_condition_mechanism;
pub mod hpo_penetrance;
mod indexed_plugin_cache;
mod installed_environment;
mod installer_prerequisites;
mod interpro_mapping_builder;
pub mod interpro_mapping_io;
mod json_text;
mod loftee_resources;
#[allow(
    dead_code,
    reason = "Publisher-checksum API awaiting installer-builder callers"
)]
mod md5;
mod mechanism_evidence;
mod mechanism_source;
mod mondo_scope;
mod mondo_scope_check;
mod pandas_low_memory;
mod pandas_polars;
mod pandas_table;
pub mod pedigree_filter;
mod pickle_reader;
mod pm1_regions_builder;
pub mod protein_domain_mapping;
mod python_args;
mod python_gzip;
mod python_io;
mod python_lines;
mod python_path;
#[allow(dead_code)] // Individual opt-in producers use distinct text/pair interfaces.
mod python_set_order;
mod python_subprocess;
mod python_text;
mod python_unicode;
mod python_url;
mod reference_resources;
mod review_workbook;
mod rust_cache;
mod sha256;
pub mod spliceai2;
mod spliceai2_install;
mod spliceai2_prepare;
mod spliceai2_scores;
pub mod spliceai_cache_input;
pub mod spliceai_cutoffs;
mod splicevault_builder;
mod splicing_cutoffs;
pub mod splicing_var_analysis;
mod tabix_index;
mod tsv_dict;
pub mod utr_anno_interpret;
pub mod variant_ids;
mod vcf_text;
mod vep_plugins;
mod vep_release;
mod yaml_config;

pub fn main_entry() {
    if let Err(error) = cli::run() {
        eprintln!("priva: {error}");
        std::process::exit(if error.is::<builder_error::RuntimeError>() {
            1
        } else {
            2
        });
    }
}

mod vcf_variant;
