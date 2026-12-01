nextflow.enable.dsl=2

include { VALIDATE_INPUTS; ANNOTATE_PREPROCESS; ANNOTATE_STEP; ANNOTATE_CADD; SPLIT_CHROMOSOMES; GATHER_PIECES; ANNOTATE_MERGE; HUB_LOOKUP; HUB_FILL; HUB_ADD; HUB_REFRESH_PLAN; FILTER_FAMILY; PRIORITIZE_COMBINE; SCORE_SPLICEAI2; PRIORITIZE_SPLICING; PRIORITIZE_UTR; PRIORITIZE_JOIN; PRIORITIZE_ACMG; PRIORITIZE_WORKBOOK } from './modules/local/compatibility'
include { INSTALL_RESOURCES } from './workflows/install'
include { RANK_PHENOTYPE_GENES } from './modules/local/phenotype_genes'

// The scientific source is deliberately retained during orchestration parity.
// Its content identity, rather than only its pathname, participates in every task hash.
def sourceDigest(root) {
    def digest = java.security.MessageDigest.getInstance('SHA-256')
    def files = []
    ['scripts', 'bin', 'modules', 'conf'].each { directory ->
        new File(root.toString(), directory).eachFileRecurse { candidate ->
            if (candidate.isFile() && !candidate.name.endsWith('.pyc') && !candidate.path.contains('__pycache__')) files << candidate
        }
    }
    ['main.nf', 'nextflow.config'].each { name -> files << new File(root.toString(), name) }
    files.sort { a, b -> a.path <=> b.path }.each { candidate ->
        digest.update(root.toPath().relativize(candidate.toPath()).toString().getBytes('UTF-8'))
        digest.update('\u0000'.getBytes('UTF-8'))
        digest.update(candidate.bytes)
    }
    digest.digest().encodeHex().toString()
}

// The install workflow's resources.lock.json, if given: hub lineages then use
// its install-step lineages; its checksum joins every task identity.
def lockFields() {
    if (!params.resources_lock) return [resources_lock: '', resources_lock_sha256: '']
    def lock = file(params.resources_lock, checkIfExists: true)
    [resources_lock: lock.toString(), resources_lock_sha256: java.security.MessageDigest.getInstance('SHA-256').digest(lock.bytes).encodeHex().toString()]
}

// --phenotype_hpo_terms: each family's HPO terms (an HPO id or exact term
// name), in the table's order, from the columns sample_id (the PED family
// identifier) and hpo_term.
def readHpoTerms(path) {
    def lines = file(path, checkIfExists: true).readLines().findAll { line -> line.trim() }
    def header = lines ? lines[0].split('\t', -1).collect { name -> name.trim() } : []
    def familyColumn = header.indexOf('sample_id')
    def termColumn = header.indexOf('hpo_term')
    if (familyColumn < 0 || termColumn < 0) error '--phenotype_hpo_terms needs the columns sample_id and hpo_term'
    def terms = [:]
    lines.drop(1).each { line ->
        def fields = line.split('\t', -1)
        def family = fields.size() > familyColumn ? fields[familyColumn].trim() : ''
        def term = fields.size() > termColumn ? fields[termColumn].trim() : ''
        if (family && term) {
            if (!terms.containsKey(family)) terms[family] = []
            terms[family].add(term)
        }
    }
    terms
}

// A setting of the configuration, '' when it is missing, empty or null.
def configSetting(path, key) {
    def line = file(path, checkIfExists: true).readLines().find { text -> text.startsWith("${key}:") }
    def value = line ? line.substring(key.length() + 1).replaceFirst(/\s+#.*$/, '').trim() : ''
    if (value.length() > 1 && value[0] == value[-1] && value[0] in ['"', "'"]) value = value.substring(1, value.length() - 1)
    value in ['null', '~'] ? '' : value
}

// The plan HUB_REFRESH_PLAN writes: which steps to refresh, and how many variants.
def readRefreshPlan(planFile) {
    new groovy.json.JsonSlurper().parse(planFile.toFile())
}

workflow {
    // --action install builds every resource as its own task (workflows/install.nf):
    //   --install_config CONFIG.yaml --resource_root FOLDER --priva_binary PRIVA
    //   [--install_outdir FOLDER] [--adopt_config OLD.yaml --adopt all --run_steps ID,ID]
    if (params.action == 'install') {
        INSTALL_RESOURCES()
    } else if (params.action == 'hub_refresh') {
        // --action hub_refresh: after an install changed a resource, annotate
        // the variants earlier hub folders hold into the current folders of
        // the steps that changed, before the next cohort needs them.
        ['annotation_hub', 'assembly', 'legacy_config', 'resource_manifest', 'software_id', 'outdir', 'priva_binary'].each { key ->
            if (!params[key]) error "Required parameter --${key} is missing"
        }
        def refreshRoot = new File(projectDir.toString()).canonicalFile
        def refreshBinary = new File(params.priva_binary.toString()).canonicalFile
        if (!refreshBinary.isFile() || !refreshBinary.canExecute()) error '--priva_binary must be an executable PriVA program'
        def refreshMeta = [family: '', base: 'hub_refresh', assembly: params.assembly, mode: 'raw',
                           source_root: refreshRoot.toString(), source_digest: sourceDigest(refreshRoot),
                           software_id: params.software_id.toString(), vcf_hub_mode: 'off', cadd_hub_mode: 'off', task_boundary: 'off',
                           priva_binary: refreshBinary.toString(),
                           priva_sha256: java.security.MessageDigest.getInstance('SHA-256').digest(refreshBinary.bytes).encodeHex().toString()] + lockFields()
        def refreshBundle = { row -> row.take(row.size() - 1) + [(row.last() instanceof List ? row.last() : [row.last()]).sort(false) { it.name }] }
        HUB_REFRESH_PLAN(Channel.of([refreshMeta, file(params.legacy_config, checkIfExists: true), file(params.resource_manifest, checkIfExists: true)]))
        def planned = HUB_REFRESH_PLAN.out.plan
        planned.subscribe { row -> log.info "Hub refresh: ${readRefreshPlan(row[3]).refresh ?: 'nothing to refresh'}" }
        VALIDATE_INPUTS(planned.filter { row -> readRefreshPlan(row[3]).refresh }
            .map { row -> [row[0], row[1], row[2], [], file(params.legacy_config), file(params.resource_manifest), []] })
        def validated = VALIDATE_INPUTS.out.validated.map(refreshBundle)
        def toLookup = validated.combine(planned.flatMap { row -> readRefreshPlan(row[3]).refresh.collect { source -> source.toString() } })
            .map { run, vcf, index, cadd, bundle, source ->
                def contract = new groovy.json.JsonSlurper().parse(bundle.find { f -> f.name == 'contract.json' }.toFile())
                [run, source, contract.hub_lineages[source].toString(), vcf, index]
            }
        HUB_LOOKUP(toLookup)
        def withNew = HUB_LOOKUP.out.split.map { run, source, lineage, known, fresh, freshIndex, count -> [run, source, lineage, known, fresh, freshIndex, count.trim().toInteger()] }
            .filter { item -> item[6] > 0 }
        def bundles = validated.map { item -> [item[4]] }
        ANNOTATE_NEW(withNew, bundles)
        def annotatedNew = ANNOTATE_NEW.out.annotated
        HUB_ADD(withNew.map { run, source, lineage, known, fresh, freshIndex, count -> [source, run, lineage, fresh] }
            .join(annotatedNew)
            .map { source, run, lineage, fresh, output -> [run, source, lineage, fresh, output] })
    } else if (params.help) {
        log.info '''PriVA workflow
Required: --input VCF.vcf.gz --assembly hg19|hg38
          --legacy_config CONFIG.yaml --resource_manifest RESOURCES.json
          --software_id PINNED_ENVIRONMENT_OR_IMAGE_ID --outdir NEW_OUTPUT_DIRECTORY
          --priva_binary PRIVA_PROGRAM (runs the task contract: priva task)
Install:  --action install --install_config CONFIG.yaml --resource_root FOLDER
          --priva_binary PRIVA_PROGRAM [--install_outdir FOLDER]
Refresh:  --action hub_refresh --annotation_hub FOLDER with the run options above
          (no --input): re-annotates stored variants for steps whose folder changed
Optional: --ped COHORT.ped --family ID --vcf_index VCF.vcf.gz.tbi
          --annotation_hub FOLDER (reuse stored annotation across runs)
          --resources_lock resources.lock.json (from --action install: hub
            folders named from install-step lineages)
          --phenotype_hpo_terms TERMS.tsv (columns sample_id, the PED family,
            and hpo_term, an HPO id or exact term name): raises the sort index
            of variants in genes ranked high for the family's terms, with
            priva hpo-gene-ranking and the installed reference (install step
            F10). On for each family with terms; families without terms rank
            as before
          Every family also gets a review workbook (*.filtered.review.xlsx):
            the top-ranked variants in the reviewers' column order
          Every PED family gets two ranked tables: the records a patient
            carries with a call DRAGEN tagged mosaic (FORMAT FT MosaicLowAF or
            MosaicHardQUAL, or FORMAT MOSAIC 1) are ranked on their own, in
            FAMILY.mosaic.filtered.* (other callers tag none)
          spliceai2_model_dir and spliceai2_python in CONFIG.yaml: the SpliceAI2
            model scores the insertions, deletions and multi-base
            substitutions its published tables do not hold (SCORE_SPLICEAI2)
The cohort VCF is validated and annotated once, one task per annotation step.
With --ped, every PED family is then filtered and prioritized in its own tasks
(--family selects one); without --ped, one run covers all samples without
family filtering. Preserve the original proband-first PED row order. Use -stub-run only for wiring tests. See README.md for configuration,
outputs and scientific-profile requirements.'''
    } else {
        ['input', 'assembly', 'legacy_config', 'resource_manifest', 'software_id', 'outdir', 'priva_binary'].each { key ->
            if (!params[key]) error "Required parameter --${key} is missing"
        }
        // Annotated mode and the old hub options were removed (November 2026):
        // --annotation_hub reuses stored annotation, and -resume a finished run.
        if (params.mode != 'raw' || params.cadd) error 'The annotated mode was removed; run from the raw VCF, with --annotation_hub to reuse stored annotation'
        if (params.vcf_hub_mode != 'off' || params.cadd_hub_mode != 'off') error '--vcf_hub_mode and --cadd_hub_mode were removed; use --annotation_hub FOLDER'
        if (!(params.assembly in ['hg19', 'hg38', 'GRCh37', 'GRCh38'])) error 'Unsupported --assembly'
        def readonlyProfile = workflow.profile.tokenize(',').contains('task_readonly')
        // 24 October 2026 CT: derive identity from the selected profile itself.
        // A separate params default can override an included profile assignment
        // (observed with pinned 25.10.4), leaving its shell and identity at odds.
        def taskBoundary = readonlyProfile ? 'bwrap' : 'off'
        if (readonlyProfile && workflow.profile.tokenize(',').contains('apptainer')) error 'Combined task_readonly/apptainer execution is not qualified; choose one profile'
        if (workflow.profile.tokenize(',').contains('test') && !workflow.stubRun) error 'The test profile requires -stub-run and is never a scientific acceptance run'
        if (workflow.profile.tokenize(',').contains('apptainer') && !params.container_image) error 'The apptainer profile requires --container_image pinned to a tested image'
        // A value starting with '-' after a space is read by Nextflow as a
        // separate flag, which leaves this parameter set to true (a boolean,
        // or the text 'true' depending on how the launch reads it).
        ['slurm_cluster_options', 'slurm_account', 'container_run_options'].each { name ->
            if (params[name] instanceof Boolean || params[name]?.toString() == 'true') error "--${name} needs a value; write it as --${name}='VALUE'"
        }
        if (params.family && !(params.family.toString() ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) error 'Unsafe family identifier'
        if (params.family && !params.ped) error '--family selects a family of the --ped file; pass --ped'
        if (!(params.input.toString().endsWith('.vcf.gz'))) error '--input must be a BGZF .vcf.gz file'
        def sourceRoot = new File(projectDir.toString()).canonicalFile
        if (!(sourceRoot.toString() ==~ /[A-Za-z0-9_\.\/:+\-]+/)) error 'Legacy shell scripts require a source path without whitespace or shell metacharacters'
        def privaBinary = new File(params.priva_binary.toString()).canonicalFile
        if (!privaBinary.isFile() || !privaBinary.canExecute()) error '--priva_binary must be an executable PriVA program'
        if (!(privaBinary.toString() ==~ /[A-Za-z0-9_\.\/:+\-]+/)) error '--priva_binary must be a path without whitespace or shell metacharacters'
        def base = new File(params.input.toString()).name.replaceFirst(/\.vcf\.gz$/, '')
        if (!(base ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) error 'Unsafe input basename'
        // The optional phenotype gene bonus: the families' HPO terms, the
        // ranking program (priva's own `priva hpo-gene-ranking`, whose bytes
        // already join every task's identity) and its reference folder, the
        // installed hpo_gene_ranking_reference_dir (install step F10
        // HPO_GENE_RANKING) as the resource manifest lists it.
        if (params.hpo_gene_ranking_binary || params.hpo_gene_ranking_reference) {
            error '--hpo_gene_ranking_binary and --hpo_gene_ranking_reference were removed: the ranking is built into priva, and its reference comes from the installation (step F10 HPO_GENE_RANKING)'
        }
        def privaSha256 = java.security.MessageDigest.getInstance('SHA-256').digest(privaBinary.bytes).encodeHex().toString()
        def phenotypeTerms = [:]
        def phenotypeRanking = [:]
        if (params.phenotype_hpo_terms) {
            def manifest = new groovy.json.JsonSlurper().parse(file(params.resource_manifest, checkIfExists: true).toFile())
            def record = manifest.resources instanceof Map ? manifest.resources.hpo_gene_ranking_reference_dir : null
            if (!(record instanceof Map) || !record.resolved_path) {
                error '--phenotype_hpo_terms needs the HPO gene ranking reference: install step F10 HPO_GENE_RANKING (--action install) sets hpo_gene_ranking_reference_dir in the configuration; then make the resource manifest again'
            }
            def rankingReference = new File(record.resolved_path.toString()).canonicalFile
            if (!['raw', 'prepared', 'hpo_graph'].every { name -> new File(rankingReference, name).isDirectory() }) error "hpo_gene_ranking_reference_dir ${rankingReference} must be a folder with raw/, prepared/ and hpo_graph/"
            if (!(rankingReference.toString() ==~ /[A-Za-z0-9_\.\/:+\-]+/)) error 'hpo_gene_ranking_reference_dir must be a path without whitespace or shell metacharacters'
            phenotypeTerms = readHpoTerms(params.phenotype_hpo_terms)
            // The reference's manifest record (size and time) joins the ranking
            // tasks' identity, so a rebuilt reference ranks again on -resume.
            phenotypeRanking = [binary: privaBinary.toString(), sha256: privaSha256, reference: rankingReference.toString(),
                                reference_record: groovy.json.JsonOutput.toJson(record)]
        }
        def meta = [family: params.family ? params.family.toString() : '', base: base, assembly: params.assembly, mode: params.mode,
                    source_root: sourceRoot.toString(), source_digest: sourceDigest(sourceRoot),
                    software_id: params.software_id.toString(), vcf_hub_mode: params.vcf_hub_mode,
                    cadd_hub_mode: params.cadd_hub_mode, task_boundary: taskBoundary,
                    // The task program's bytes, not only its path, join every task hash.
                    priva_binary: privaBinary.toString(),
                    priva_sha256: privaSha256] + lockFields()
        // This check executes outside the task cache. A fully cached -resume
        // still verifies external resources and the published run identity.
        def launchCommand = [meta.priva_binary, 'task', 'launch',
            '--vcf', file(params.input, checkIfExists: true).toString(),
            '--vcf-index', file(params.vcf_index ?: "${params.input}.tbi", checkIfExists: true).toString(),
            '--config', file(params.legacy_config, checkIfExists: true).toString(),
            '--resources', file(params.resource_manifest, checkIfExists: true).toString(),
            '--assembly', meta.assembly.toString(), '--mode', meta.mode.toString(),
            '--legacy-root', meta.source_root, '--source-digest', meta.source_digest,
            '--software-id', meta.software_id, '--vcf-hub-mode', meta.vcf_hub_mode.toString(),
            '--cadd-hub-mode', meta.cadd_hub_mode.toString(), '--outdir', params.outdir.toString(),
            '--task-boundary', meta.task_boundary.toString(),
            '--annotation-cpus', params.annotation_cpus.toString(), '--family-cpus', params.family_cpus.toString()]
        if (params.ped) launchCommand.addAll(['--ped', file(params.ped, checkIfExists: true).toString()])
        if (meta.family) launchCommand.addAll(['--family', meta.family])
        if (workflow.stubRun) launchCommand.add('--stub')
        // The check's own message joins the error, so it stays in .nextflow.log.
        def preflight = new ProcessBuilder(launchCommand).redirectErrorStream(true).start()
        def report = preflight.inputStream.text.readLines().findAll { it.trim() }
        if (preflight.waitFor() != 0) error "Launch-time resource/output contract validation failed: ${report.takeRight(5).join(' | ')}"
        report.each { log.info it }
        def inputs = Channel.of(tuple(meta,
            file(params.input, checkIfExists: true),
            file(params.vcf_index ?: "${params.input}.tbi", checkIfExists: true),
            params.ped ? file(params.ped, checkIfExists: true) : [],
            file(params.legacy_config, checkIfExists: true),
            file(params.resource_manifest, checkIfExists: true),
            []))
        // The bundle passes between tasks as its files, not as a folder: a
        // folder's own size and time on network file systems can differ
        // between reads, which would change the task hash and defeat -resume.
        // Sorting by name keeps the list order, also part of the hash, fixed.
        def bundleLast = { row -> row.take(row.size() - 1) + [(row.last() instanceof List ? row.last() : [row.last()]).sort(false) { it.name }] }
        VALIDATE_INPUTS(inputs)
        // The validated contract lists the families this run covers; none
        // (no PED) is one run without a family, written as ''.
        def families = VALIDATE_INPUTS.out.validated.flatMap { row ->
            def contract = row.last().find { it.name == 'contract.json' }
            def listed = new groovy.json.JsonSlurper().parse(contract.toFile()).families
            listed ? listed.collect { it.toString() } : ['']
        }
        // Annotation runs as one task per step (rust/src/pipeline_steps).
        ANNOTATE_PREPROCESS(VALIDATE_INPUTS.out.validated.map(bundleLast).map { run, vcf, index, cadd, bundle -> [run, vcf, index, bundle] })
        def preprocessed = ANNOTATE_PREPROCESS.out.preprocessed.map(bundleLast)
        // Each annotation step's output, as [source, file]: gnomad, clinvar,
        // control, vep (VCFs with every preprocessed record) and cadd (table).
        def stepOutputs = Channel.empty()
        if (params.annotation_hub) {
            // Hub: each step's stored results are looked up first; the step
            // runs only on new variants; fill rebuilds its full output; add
            // stores the new results (hub folders named in the contract).
            def toLookup = preprocessed.flatMap { run, vcf, index, bundle ->
                def contract = new groovy.json.JsonSlurper().parse(bundle.find { f -> f.name == 'contract.json' }.toFile())
                ['gnomad', 'clinvar', 'control', 'vep', 'cadd'].collect { source -> [run, source, contract.hub_lineages[source].toString(), vcf, index] }
            }
            HUB_LOOKUP(toLookup)
            def lookedUp = HUB_LOOKUP.out.split.map { run, source, lineage, known, fresh, freshIndex, count -> [run, source, lineage, known, fresh, freshIndex, count.trim().toInteger()] }
            def withNew = lookedUp.filter { item -> item[6] > 0 }
            // VEP and CADD run on one sites-only piece per chromosome.
            ANNOTATE_NEW(withNew, preprocessed.map { item -> [item[3]] })
            def annotatedNew = ANNOTATE_NEW.out.annotated
            def noNew = file("${projectDir}/assets/hub_no_new_variants")
            def stepResults = annotatedNew.mix(lookedUp.filter { item -> item[6] == 0 }.map { item -> [item[1], noNew] })
            def toFill = lookedUp.map { run, source, lineage, known, fresh, freshIndex, count -> [source, run, known] }
                .join(stepResults)
                .combine(preprocessed.map { item -> [item[1], item[2]] })
                .map { source, run, known, output, vcf, index -> [run, source, vcf, index, known, output] }
            HUB_FILL(toFill)
            def toAdd = withNew.filter { item -> item[2] != 'off' }
                .map { run, source, lineage, known, fresh, freshIndex, count -> [source, run, lineage, fresh] }
                .join(annotatedNew)
                .map { source, run, lineage, fresh, output -> [run, source, lineage, fresh, output] }
            HUB_ADD(toAdd)
            stepOutputs = HUB_FILL.out.filled.map { run, source, output -> [source, output] }
        } else {
            // gnomAD, ClinVar, control cohort and VEP at the same time, and CADD.
            // Without the hub VEP and CADD run whole: the merge needs each
            // step's VCF with its genotype columns.
            ANNOTATE_STEP(preprocessed.combine(Channel.of('gnomad', 'clinvar', 'control', 'vep'))
                .map { run, vcf, index, bundle, step -> [run, step, '', vcf, index, bundle] })
            ANNOTATE_CADD(preprocessed.map { run, vcf, index, bundle -> [run, '', vcf, index, bundle] })
            stepOutputs = ANNOTATE_STEP.out.annotated.map { run, source, piece, output -> [source, output] }
                .mix(ANNOTATE_CADD.out.cadd.map { run, piece, output -> ['cadd', output] })
        }
        def byStep = stepOutputs.branch { item ->
            gnomad: item[0] == 'gnomad'
            clinvar: item[0] == 'clinvar'
            control: item[0] == 'control'
            vep: item[0] == 'vep'
            cadd: item[0] == 'cadd'
        }
        // One cohort per run, so combine joins exactly one item of each.
        def toMerge = preprocessed
            .combine(byStep.gnomad.map { it[1] })
            .combine(byStep.clinvar.map { it[1] })
            .combine(byStep.control.map { it[1] })
            .combine(byStep.vep.map { it[1] })
            .combine(byStep.cadd.map { it[1] })
            .map { run, vcf, index, bundle, gnomad, clinvar, control, vep, cadd -> [run, vcf, index, gnomad, clinvar, control, vep, cadd, bundle] }
        ANNOTATE_MERGE(toMerge)
        def annotated = ANNOTATE_MERGE.out.annotated.map(bundleLast)
        // One filtration task per family: (meta, family, vcf, index, cadd, bundle).
        FILTER_FAMILY(annotated.combine(families).map { run, vcf, index, cadd, bundle, family -> [run, family, vcf, index, cadd, bundle] })
        // Families prioritize with their filtered CADD table; the no-pedigree
        // run uses the whole annotation CADD table, as the shell workflow did.
        // A family's mosaic callset (the records a patient carries with a call
        // DRAGEN tagged mosaic) is prioritized on its own: meta.callset 'mosaic'.
        // Joins below match a family's tables by [family, callset].
        def toPrioritize = FILTER_FAMILY.out.filtered.map(bundleLast)
            .combine(annotated.map { it[3] })
            .map { run, family, vcf, index, cadd, bundle, cohortCadd -> [run, family, vcf, index, family ? cadd : cohortCadd, bundle] }
            .mix(FILTER_FAMILY.out.mosaic.map(bundleLast)
                .map { run, family, vcf, index, cadd, bundle -> [run + [callset: 'mosaic'], family, vcf, index, cadd, bundle] })
        // Prioritization per family, one task per step: combine, then splicing
        // and 5' UTR side by side on copies of the table, join, then ACMG.
        PRIORITIZE_COMBINE(toPrioritize)
        def combined = PRIORITIZE_COMBINE.out.table.map(bundleLast)
        // With the SpliceAI2 model's weights in the configuration, the table's
        // empty SpliceAI scores are filled before any step reads them.
        if (configSetting(params.legacy_config, 'spliceai2_model_dir')) {
            SCORE_SPLICEAI2(combined)
            combined = SCORE_SPLICEAI2.out.table.map(bundleLast)
        }
        PRIORITIZE_SPLICING(combined)
        PRIORITIZE_UTR(combined)
        def toJoin = combined.map { run, family, table, bundle -> [[family, run.callset ?: ''], run, family, table, bundle] }
            .join(PRIORITIZE_SPLICING.out.table.map { run, family, table -> [[family, run.callset ?: ''], table] })
            .join(PRIORITIZE_UTR.out.table.map { run, family, table -> [[family, run.callset ?: ''], table] })
            .map { key, run, family, table, bundle, splicing, utr -> [run, family, table, splicing, utr, bundle] }
        PRIORITIZE_JOIN(toJoin)
        // The phenotype gene bonus is on for each family that --phenotype_hpo_terms
        // gives HPO terms for (its proband's terms): that family gets its genes
        // ranked, and its ACMG task the ranking. A family without terms ranks as
        // before with an empty list; the log names such families, and the terms
        // of families not in this run, so a mistyped family ID is easy to see.
        def rankings = Channel.empty()
        if (phenotypeRanking) {
            def rankedFamilies = families.toList().flatMap { listed ->
                def absent = phenotypeTerms.keySet().findAll { family -> !(family in listed) }
                if (absent) log.warn "HPO terms of families not in this run are left out: ${absent.sort().join(', ')}"
                def ranked = listed.findAll { family -> phenotypeTerms.containsKey(family) }
                def unranked = listed.findAll { family -> !phenotypeTerms.containsKey(family) }
                log.info "Phenotype gene bonus is on for ${ranked.size()} of ${listed.size()} families"
                if (unranked) log.warn "Phenotype gene bonus is off for families without HPO terms: ${unranked.collect { family -> family ?: '(no PED family)' }.sort().join(', ')}"
                ranked
            }
            RANK_PHENOTYPE_GENES(rankedFamilies.map { family -> [family, phenotypeTerms[family], phenotypeRanking] })
            rankings = RANK_PHENOTYPE_GENES.out.ranking
        }
        // Both callsets of a family use the family's gene ranking.
        def callsetRankings = rankings.flatMap { family, ranking -> [[[family, ''], ranking], [[family, 'mosaic'], ranking]] }
        // Other callsets' partner tables for BP2 and PM3 (PriVA-SV's), for each
        // family's own callset, and ClinGen's transcripts and verdicts (user,
        // 1 December 2026).
        def partnerFiles = params.partner_tables ? files(params.partner_tables, checkIfExists: true) : []
        def clingenFile = params.clingen_targets ? file(params.clingen_targets, checkIfExists: true) : []
        def toAcmg = PRIORITIZE_JOIN.out.table.map(bundleLast)
            .map { run, family, table, bundle -> [[family, run.callset ?: ''], run, family, table, bundle] }
            .join(callsetRankings, remainder: true)
            .filter { item -> item[1] != null }
            .map { key, run, family, table, bundle, ranking -> [run, family, table, ranking ?: [], run.callset ? [] : partnerFiles, clingenFile, bundle] }
        PRIORITIZE_ACMG(toAcmg)
        // Every family's review workbook, from its ranked table and, where it
        // has one, its gene ranking.
        def toWorkbook = PRIORITIZE_ACMG.out.tables
            .map { run, family, table, criteria -> [[family, run.callset ?: ''], table] }
            .join(toAcmg.map { run, family, table, ranking, partners, clingen, bundle -> [[family, run.callset ?: ''], run, family, ranking, bundle] })
            .map { key, table, run, family, ranking, bundle -> [run, family, table, ranking, bundle] }
        PRIORITIZE_WORKBOOK(toWorkbook)
    }
}

// The annotation steps' outputs for the new variants a hub lookup found, as
// [source, file]. gnomAD, ClinVar and the control cohort run as one task
// each. VEP and CADD run on one sites-only piece per chromosome, each piece
// its own task, and the pieces' outputs are gathered back in the VCF's
// chromosome order: in one cohort task VEP kept about 12 of its 24 CPUs busy
// and CADD about 1 (TruPath job 1542089, 14 November 2026).
workflow ANNOTATE_NEW {
    take:
    withNew // [run, source, lineage, known, fresh, freshIndex, count]
    bundles // [bundle]
    main:
    SPLIT_CHROMOSOMES(withNew.filter { item -> item[1] in ['vep', 'cadd'] }
        .map { run, source, lineage, known, fresh, freshIndex, count -> [run, source, fresh, freshIndex] })
    // [run, step, piece, vcf, index]; a piece is named NNN_CHROM in file order.
    def pieces = SPLIT_CHROMOSOMES.out.pieces.flatMap { run, step, vcfs, indexes ->
        def files = [vcfs].flatten().sort { it.name }
        def indexFiles = [indexes].flatten().sort { it.name }
        files.withIndex().collect { vcf, n -> [run, step, vcf.name.replaceAll(/\.vcf\.gz$/, ''), vcf, indexFiles[n]] }
    }
    def pieceCounts = SPLIT_CHROMOSOMES.out.pieces.map { run, step, vcfs, indexes -> [step, [vcfs].flatten().size()] }
    ANNOTATE_STEP(withNew.filter { item -> !(item[1] in ['vep', 'cadd']) }
            .map { run, source, lineage, known, fresh, freshIndex, count -> [run, source, '', fresh, freshIndex] }
        .mix(pieces.filter { item -> item[1] == 'vep' })
        .combine(bundles)
        .map { run, step, piece, vcf, index, bundle -> [run, step, piece, vcf, index, bundle] })
    ANNOTATE_CADD(pieces.filter { item -> item[1] == 'cadd' }.combine(bundles)
        .map { run, step, piece, vcf, index, bundle -> [run, piece, vcf, index, bundle] })
    // Each step's piece outputs, grouped as soon as all its pieces are done
    // and put back in piece order.
    def pieceOutputs = ANNOTATE_STEP.out.annotated.filter { item -> item[2] }
        .map { run, step, piece, output -> [step, run, piece, output] }
        .mix(ANNOTATE_CADD.out.cadd.map { run, piece, output -> ['cadd', run, piece, output] })
        .combine(pieceCounts, by: 0)
        .map { step, run, piece, output, count -> [groupKey(step, count), run, piece, output] }
        .groupTuple()
        .map { key, runs, names, outputs ->
            [runs[0], key.getGroupTarget(), [names, outputs].transpose().sort { it[0] }.collect { it[1] }]
        }
    GATHER_PIECES(pieceOutputs)
    emit:
    annotated = ANNOTATE_STEP.out.annotated.filter { item -> !item[2] }
        .map { run, source, piece, output -> [source, output] }
        .mix(GATHER_PIECES.out.gathered.map { run, step, output -> [step, output] })
}
