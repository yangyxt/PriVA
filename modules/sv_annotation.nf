// The annotation tasks of the SV workflow that run after the frequency
// filters, on the records those kept (user, 23 November 2026: "Then we can
// perform the NMD_projector inside a task. Then the domain hit and other
// PriVA cache ... reuse based annotation task. Then the SV-classify").

// nmd_projector (github.com/yangyxt/nmd_projector) on the kept records:
// each record's effect on every transcript of the chosen set, from the
// changed sequence. Its tools come from its own environment
// (params.nmd_env: bcftools, samtools, gffread, seqkit, tabix) and its
// checkout (params.nmd_repo: nmd_projector.sh and the built binary). With
// --splice_site_map (0.8.0, the splice sites of every isoform; the separate
// SPLICE_SITE_ANNOTATION task was moved into nmd_projector on 28 November
// 2026) it also writes the sites each record changes and those nearby, the
// isoforms that use each lost site and the sites other isoforms use near it
// as outcomes; with --splicevault_table the outcomes RNA data have seen.
// With --promoter_bed (0.9.0, the promoter features of Ensembl's regulatory
// build) a transcript lying wholly inside an inversion is intact only when
// its promoter is inverted with it; --promoter_window bases before the
// transcription start stand in where no feature covers the start.
process NMD_PROJECTOR {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    cpus params.nmd_cpus
    memory params.nmd_memory
    time params.nmd_time

    input:
    tuple val(stem), path(vcf), path(ids)
    path fasta
    path fasta_index
    path annotation
    val nmd_env
    val nmd_repo
    path site_map
    path site_map_index
    path splicevault
    path splicevault_index
    path promoters

    output:
    tuple val(stem), path("${stem}_NMD_Projector.tsv"), emit: table
    path "${stem}_NMD_Projector.log", emit: log
    path "${stem}_NMD_Projector_Counts.tsv", emit: counts
    tuple val(stem), path("${stem}_NMD_Projector_Splice_Sites.tsv"), emit: splice_sites, optional: true
    tuple val(stem), path("${stem}_NMD_Projector_Splice_Outcomes.tsv"), emit: splice_outcomes, optional: true

    script:
    def bin = params.nmd_binary ?: "${nmd_repo}/target/release/nmd_projector"
    def map = site_map ? "-m '${site_map}' -w ${params.splice_site_window}" : ''
    def sv = splicevault ? "-s '${splicevault}'" : ''
    def prom = promoters ? "-r '${promoters}' -u ${params.promoter_window}" : ''
    def need = site_map ? 'splice_site_isoforms' : 'start_search'
    def version = site_map ? '0.8.0' : '0.5.0'
    """
    export PATH="${nmd_env}/bin:\$PATH"
    # the promoter check of whole-transcript inversions needs 0.9.0
    if [ -n "${prom}" ]; then
        case "\$("${bin}" --version)" in
            "nmd_projector 0."[0-8].*)
                echo "nmd_projector 0.9.0 or later is needed for --promoter_bed: \$("${bin}" --version)" >&2
                exit 1 ;;
        esac
    fi
    # the kept records only, without genotypes
    bcftools view -G -i 'ID=@${ids}' -Oz -o kept.vcf.gz "${vcf}"
    bash "${nmd_repo}/nmd_projector.sh" -v kept.vcf.gz -f "${fasta}" \\
        -a "${annotation}" -g ${params.nmd_transcript_set} ${map} ${sv} ${prom} \\
        -t ${task.cpus} -b "${bin}" -o run
    # the columns read downstream (and, with the site map, its own column)
    if ! head -1 run/nmd_projector.tsv | tr '\\t' '\\n' | grep -qx ${need}; then
        echo "nmd_projector ${version} or later is needed: \$("${bin}" --version)" >&2
        exit 1
    fi
    mv run/nmd_projector.tsv "${stem}_NMD_Projector.tsv"
    mv run/nmd_projector.log "${stem}_NMD_Projector.log"
    if [ -s run/nmd_projector_splice_sites.tsv ]; then
        mv run/nmd_projector_splice_sites.tsv "${stem}_NMD_Projector_Splice_Sites.tsv"
    fi
    if [ -s run/nmd_projector_splice_outcomes.tsv ]; then
        mv run/nmd_projector_splice_outcomes.tsv "${stem}_NMD_Projector_Splice_Outcomes.tsv"
    fi
    {
        printf 'count\\tvalue\\nnmd_projector\\t%s\\nkept_records\\t%s\\nrows\\t%s\\n' \\
            "\$("${bin}" --version)" "\$(grep -c . "${ids}" || true)" \\
            "\$((\$(wc -l < "${stem}_NMD_Projector.tsv") - 1))"
        # the record table: column 7 affected sites, column 10 nearby ones
        if [ -s "${stem}_NMD_Projector_Splice_Sites.tsv" ]; then
            awk -F'\\t' 'NR > 1 { n++; if (\$7 > 0) a++; if (\$10 > 0) b++ }
                END { printf "splice_site_records\\t%d\\nrecords_changing_a_splice_site\\t%d\\nrecords_with_nearby_splice_sites\\t%d\\n", n, a, b }' \\
                "${stem}_NMD_Projector_Splice_Sites.tsv"
        fi
        # whole-transcript inversions by what they do to the promoter (0.9.0)
        if [ -n "${prom}" ]; then
            awk -F'\\t' 'NR == 1 { for (i = 1; i <= NF; i++) if (\$i == "note") c = i; next }
                c { if (index(\$c, "whole transcript inverted with its promoter")) a++
                    else if (index(\$c, "whole transcript inverted, but its promoter is cut")) b++
                    else if (index(\$c, "promoter left behind")) l++
                    else if (index(\$c, "whole transcript inverted, but its 5") && index(\$c, "breakpoint is imprecise")) m++ }
                END { printf "whole_inversion_promoter_carried\\t%d\\nwhole_inversion_promoter_cut\\t%d\\nwhole_inversion_promoter_left_behind\\t%d\\nwhole_inversion_promoter_imprecise\\t%d\\n", a, b, l, m }' \\
                "${stem}_NMD_Projector.tsv"
        fi
    } > "${stem}_NMD_Projector_Counts.tsv"
    """
}

// The protein change of each kept record on each Ensembl transcript, for
// PS1 and PM5, written by Ensembl VEP 116.3 itself (PriVA's own install:
// params.vep_env, vep_cache, vep_plugins, vep_fasta), the program that wrote
// PriVA's ClinVar index, with the options that shape its HGVSp and
// Protein_position (user, 29 November 2026: "THe mature tools features need
// to be reused as much as possible instead of inventing wheels from scratch,
// unless we have to", then "Check, then switch"; it replaces nmd_projector
// 0.10.0's own text). Written-out records go to VEP as they are, symbolic
// deletions, tandem duplications and inversions with exact ends written out
// from the FASTA; breakends and other records get none (bin/
// vep_protein_change.sh). A record Nirvana already gives a protein change
// (an HGVSp on any of its transcripts of params.transcript_source) does not go
// to VEP: join-concepts takes Nirvana's own (user, 29 November 2026: "IF
// NirVanna already has the HGVSp for the query records, then we reuse it
// instead of launching VEP ourselves").
process VEP_PROTEIN_CHANGE {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    cpus params.vep_cpus
    memory params.vep_memory
    time params.vep_time

    input:
    tuple val(stem), path(vcf), path(ids), path(nirvana_json), path(nirvana_index)
    path fasta
    path fasta_index
    val vep_env
    val vep_cache
    val vep_plugins

    output:
    tuple val(stem), path("${stem}_VEP_Protein_Change.tsv.gz"), emit: table
    path "${stem}_VEP_Protein_Change_Counts.tsv", emit: counts

    script:
    """
    export PATH="${vep_env}/bin:\$PATH"
    if [ -d "${vep_env}/libexec/bcftools" ]; then
        export BCFTOOLS_PLUGINS="${vep_env}/libexec/bcftools"
    fi
    # the kept records Nirvana already gives an HGVSp: left to Nirvana
    privasv nirvana-query --json "${nirvana_json}" --index "${nirvana_index}" \\
        --ids "${ids}" --per variants.transcripts \\
        --where ".source=${params.transcript_source}" \\
        --fields "variant_id=id,hgvsp=.hgvsp" --out nirvana_hgvsp.tsv.gz
    gzip -dc nirvana_hgvsp.tsv.gz \\
        | awk -F'\\t' 'NR > 1 && \$2 != "" && \$2 != "." { print \$1 }' \\
        | sort -u > with_nirvana_hgvsp.txt
    # the kept records only, without genotypes
    bcftools view -G -i 'ID=@${ids}' -Oz -o kept.vcf.gz "${vcf}"
    vep_protein_change.sh -i kept.vcf.gz -f "${fasta}" -c "${vep_cache}" \\
        -p "${vep_plugins}" -r ${params.vep_cache_release} -t ${task.cpus} \\
        -x ${params.vep_max_written_out} -s with_nirvana_hgvsp.txt \\
        -o "${stem}_VEP_Protein_Change.tsv.gz" \\
        -k "${stem}_VEP_Protein_Change_Counts.tsv"
    """
}

// Everything that is looked up in caches made from PriVA's own caches
// (the bundle folder, see README), for the rows of the nmd_projector
// table: the protein domains a change hits and whether PriVA calls them
// functional or intolerant, the expression of the affected exons, the
// transcript values of the Nirvana JSON (read for these records through
// the index), and from all of them PriVA's criteria PVS1, PM4 and BP3; with
// VEP's protein change (VEP_PROTEIN_CHANGE, or [] without VEP) and the known
// changes, PS1 and PM5; with the records table of CADD_SV_INPUT and CADD-SV's
// score table of CADD_SV (or [] and [] without CADD-SV), PP3 and BP4.
process PRIVA_CACHE_ANNOTATION {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(nmd_table), path(protein_change), path(ids),
        path(nirvana_json), path(nirvana_index), path(cadd_sv_records),
        path(cadd_sv_scores)
    path domain_spans
    path intolerant_list
    path domain_judgement
    path annotation
    path pext_mean
    path pext_tissues, stageAs: 'tissues/*'
    path gene_gate
    path exon_af
    path repeats
    path pm1_regions
    path known_changes, stageAs: 'known/*'

    output:
    tuple val(stem), path("${stem}_Domain_Lookup.tsv"), emit: domains
    tuple val(stem), path("${stem}_Expression_Lookup.tsv"), emit: expression
    tuple val(stem), path("${stem}_Concepts.tsv"), emit: concepts
    tuple val(stem), path("${stem}_ACMG_Criteria.tsv"), emit: criteria
    path "${stem}_*_Counts.tsv", emit: counts

    script:
    def pm1 = pm1_regions ? "--pm1-regions \"${pm1_regions}\"" : ''
    def change = protein_change ? "--protein-change \"${protein_change}\"" : ''
    def cadd = (cadd_sv_records && cadd_sv_scores)
        ? "--cadd-sv-records \"${cadd_sv_records}\" --cadd-sv-scores \"${cadd_sv_scores}\"" : ''
    """
    # PS1 and PM5: each known-change file as its name (without .tsv.gz)=path
    known_args=()
    for f in known/*; do
        if [ -e "\$f" ]; then
            n=\$(basename "\$f"); known_args+=(--known-changes "\${n%%.tsv*}=\$f")
        fi
    done
    tissue_args=()
    for f in tissues/*.bw; do
        if [ -e "\$f" ]; then
            tissue_args+=(--pext-tissue "\$f")
        fi
    done
    privasv nirvana-query --json "${nirvana_json}" \\
        --index "${nirvana_index}" --ids "${ids}" \\
        --per variants.transcripts \\
        --where ".source=${params.transcript_source}" \\
        --fields "\$(privasv nirvana-fields --for concepts)" \\
        --out nirvana_transcripts.tsv.gz \\
        --counts "${stem}_Concepts_Reader_Counts.tsv"
    privasv domain-lookup --nmd-table "${nmd_table}" \\
        --spans "${domain_spans}" --intolerant "${intolerant_list}" \\
        --judgement "${domain_judgement}" \\
        --out "${stem}_Domain_Lookup.tsv" \\
        --counts "${stem}_Domain_Lookup_Counts.tsv"
    privasv expression-lookup --nmd-table "${nmd_table}" \\
        --annotation "${annotation}" --pext-mean "${pext_mean}" \\
        --out "${stem}_Expression_Lookup.tsv" \\
        --counts "${stem}_Expression_Lookup_Counts.tsv" \\
        \${tissue_args[@]+"\${tissue_args[@]}"}
    privasv join-concepts --nmd-table "${nmd_table}" ${change} \\
        --nirvana-transcripts nirvana_transcripts.tsv.gz \\
        --biotypes "${params.biotypes}" \\
        --outside-consequences "${params.outside_consequences}" \\
        --domain-lookup "${stem}_Domain_Lookup.tsv" \\
        --expression-lookup "${stem}_Expression_Lookup.tsv" \\
        --out "${stem}_Concepts.tsv" \\
        --counts "${stem}_Concepts_Counts.tsv"
    privasv acmg-criteria --concepts "${stem}_Concepts.tsv" \\
        --gene-gate "${gene_gate}" --exon-af "${exon_af}" \\
        --repeats "${repeats}" ${pm1} ${cadd} \\
        \${known_args[@]+"\${known_args[@]}"} \\
        --out "${stem}_ACMG_Criteria.tsv" \\
        --counts "${stem}_ACMG_Criteria_Counts.tsv"
    """
}

// PS3, BS3, PP5 and BP6 from the ClinVar entries the Nirvana JSON gives
// the kept records (read through the index).
process CLINVAR_CRITERIA {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(ids), path(nirvana_json), path(nirvana_index)

    output:
    tuple val(stem), path("${stem}_ClinVar_Criteria.tsv"), emit: table
    path "${stem}_ClinVar_Criteria_Counts.tsv", emit: counts

    script:
    """
    privasv nirvana-query --json "${nirvana_json}" \\
        --index "${nirvana_index}" --ids "${ids}" \\
        --fields "\$(privasv nirvana-fields --for clinvar)" \\
        --out nirvana_clinvar.tsv.gz
    privasv clinvar-criteria --nirvana-clinvar nirvana_clinvar.tsv.gz \\
        --min-mutual-overlap ${params.clinvar_min_mutual_overlap} \\
        --out "${stem}_ClinVar_Criteria.tsv" \\
        --counts "${stem}_ClinVar_Criteria_Counts.tsv"
    """
}

// The genes section of a Nirvana JSON as a small table: gnomAD
// constraint and ClinGen haploinsufficiency per gene, for the ranking.
// ---- PriVA's control counts, PP1 and phase (24 November 2026) ----
// The cohort's own unaffected people as controls (PriVA's fallback when no
// control VCF is given): allele counts per kept record, from the cohort
// VCF as the caller reported its genotypes.
process COHORT_CONTROLS {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(vcf), path(ids)
    path ped

    output:
    tuple val(stem), path("${stem}_Cohort_Controls.tsv"), emit: table
    path "${stem}_Cohort_Controls_Counts.tsv", emit: counts

    script:
    def keep = ids ? "--keep-ids \"${ids}\"" : ''
    """
    privasv cohort-controls --vcf "${vcf}" --ped "${ped}" ${keep} \\
        --out "${stem}_Cohort_Controls.tsv" \\
        --counts "${stem}_Cohort_Controls_Counts.tsv"
    """
}

// PriVA's co-segregation counts over a multi-family VCF (--pp1_vcf with
// --pp1_ped); the task exists only when both are given.
process PP1_SEGREGATION {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(ids)
    path pp1_vcf
    path pp1_ped

    output:
    tuple val(stem), path("${stem}_PP1_Segregation.tsv"), emit: table
    path "${stem}_PP1_Segregation_Counts.tsv", emit: counts

    script:
    """
    privasv pp1-segregation --vcf "${pp1_vcf}" --ped "${pp1_ped}" \\
        --keep-ids "${ids}" \\
        --out "${stem}_PP1_Segregation.tsv" \\
        --counts "${stem}_PP1_Segregation_Counts.tsv"
    """
}

// Cis or trans with a pathogenic variant of the same gene, for BP2 and PM3:
// the classed SV records of all cohort files against each other and, with
// --small_variant_tables, against the pathogenic small variants of the
// same people (PriVA's family tables). Since 29 November 2026 it also lists
// the second alleles of each likely pathogenic or pathogenic record (the
// gene's other such SV records, and small variants of PriVA's ACMG_class
// pathogenic, likely pathogenic or uncertain, with their copy) for SV_RANK.
process SV_PHASE {
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    path class_tables, stageAs: 'class/*'
    path vcfs, stageAs: 'vcf/*'
    path ped
    path small_variants, stageAs: 'small/*'
    val name

    output:
    path "${name}_SV_Phase.tsv", emit: table
    path "${name}_SV_Phase_Counts.tsv", emit: counts

    script:
    def small = small_variants
        ? "--small-variants small/* --small-variant-gene-column \"${params.small_variant_gene_column}\"" +
            " --small-variant-class-column \"${params.small_variant_class_column}\"" : ''
    """
    privasv sv-phase --class class/* --vcf vcf/* --ped "${ped}" ${small} \\
        --out "${name}_SV_Phase.tsv" \\
        --counts "${name}_SV_Phase_Counts.tsv"
    """
}

process GENE_VALUES {
    tag "${stem}"
    memory params.judge_memory
    time params.judge_time

    input:
    tuple val(stem), path(nirvana_json), path(nirvana_index)

    output:
    path "${stem}_Gene_Values.tsv", emit: table

    script:
    """
    privasv nirvana-query --json "${nirvana_json}" \\
        --index "${nirvana_index}" --section genes \\
        --fields "\$(privasv nirvana-fields --for genes)" \\
        --out "${stem}_Gene_Values.tsv"
    """
}

// PriVA's ranking of the classed records per family, over all cohort
// files together, and the first candidate shortlist per family. With the
// table of SV_PHASE, a likely pathogenic record in a recessive gene with a
// likely pathogenic second allele on the other copy (an SV record or a small
// variant) is ranked as two hits (since 29 November 2026).
process SV_RANK {
    tag "${name}"
    publishDir params.outdir, mode: 'copy'
    memory params.judge_memory
    time params.judge_time

    input:
    path class_tables, stageAs: 'class/*'
    path frequency_tables, stageAs: 'frequency/*'
    path gene_tables, stageAs: 'genes/*'
    path phenotype_genes, stageAs: 'phenotype_genes'
    path dispensable_genes
    path relevant_genes
    path control_tables, stageAs: 'controls/*'
    path phase_table, stageAs: 'phase/*'
    val name

    output:
    path "${name}_SV_Ranked.tsv", emit: ranked
    path "${name}_SV_Candidates.tsv", emit: candidates
    // one prioritized table per family (privasv 0.20.0; user, 29 November
    // 2026: "Each family should come with a prioritized SV table")
    path "${name}_SV_Prioritized_Per_Family", emit: per_family
    path "${name}_SV_Rank_Counts.tsv", emit: counts

    script:
    // each row's inheritance is in the class tables (variant_inheritance and
    // variant_penetrance of PriVA's hub)
    def ph = phenotype_genes ? '--phenotype-genes-dir phenotype_genes' : ''
    def dis = dispensable_genes ? "--dispensable-genes \"${dispensable_genes}\"" : ''
    def rel = relevant_genes ? "--relevant-genes \"${relevant_genes}\"" : ''
    def con = control_tables ? '--controls controls/*' : ''
    def second = phase_table ? '--phase phase/*' : ''
    """
    privasv sv-rank --class class/* --frequency frequency/* \\
        --genes genes/* ${ph} ${dis} ${rel} ${con} ${second} \\
        --top ${params.rank_top} \\
        --out "${name}_SV_Ranked.tsv" \\
        --out-candidates "${name}_SV_Candidates.tsv" \\
        --per-family-dir "${name}_SV_Prioritized_Per_Family" \\
        --counts "${name}_SV_Rank_Counts.tsv"
    """
}
