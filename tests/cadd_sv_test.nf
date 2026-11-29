// Runs the two CADD-SV tasks (modules/cadd_sv.nf) alone on one VCF and one
// list of record IDs: the made-up-data test of tests/test_cadd_sv.sh.
// Settings: tests/cadd_sv_test.config.
include { CADD_SV_INPUT; CADD_SV } from '../modules/cadd_sv.nf'

workflow {
    cin = CADD_SV_INPUT(
        channel.of([params.stem, file(params.cohort_vcf), file(params.kept_ids)]))
    CADD_SV(cin.bed, params.cadd_sv_env, params.cadd_sv_annotations,
        params.cadd_sv_images)
}
