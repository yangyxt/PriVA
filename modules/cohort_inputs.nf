// Cohort inputs of the CNV and TR workflows, with bcftools: the
// per-chromosome CNV files joined into one cohort VCF, the per-person
// repeat VCFs merged into one cohort VCF; and the STRchive loci file
// written as a table (Python standard library only).

process CNV_CONCAT {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    path parts, stageAs: 'parts/*'
    val stem

    output:
    tuple val(stem), path("${stem}.vcf.gz"), emit: vcf
    path "${stem}_Concat_Counts.tsv", emit: counts

    script:
    """
    ls parts/*.vcf.gz | sort -V > parts.txt
    bcftools concat --file-list parts.txt -Oz -o "${stem}.vcf.gz"
    printf 'count\\tvalue\\nparts\\t%s\\nrecords\\t%s\\n' \\
        "\$(wc -l < parts.txt)" \\
        "\$(bcftools view -H "${stem}.vcf.gz" | wc -l)" > "${stem}_Concat_Counts.tsv"
    """
}

process TR_MERGE {
    tag "${stem}"
    publishDir params.outdir, mode: 'copy'

    input:
    path people, stageAs: 'people/*'
    val stem
    tuple val(check_stem), path(check)

    output:
    tuple val(stem), path("${stem}.vcf.gz"), emit: vcf
    path "${stem}_Merge_Counts.tsv", emit: counts

    script:
    """
    : > list.txt
    mkdir -p bgzf
    for f in people/*.vcf.gz; do
        b="bgzf/\$(basename "\$f")"
        # FILTER is the default verdict: a locus a person's call failed
        # becomes a missing genotype for that person after the merge
        bcftools view -f PASS,. -Oz -o "\$b" "\$f"
        bcftools index -t "\$b"
        echo "\$b" >> list.txt
    done
    # -m all: one record per locus, whatever repeat alleles each person has
    bcftools merge -m all --file-list list.txt -Oz -o "${stem}.vcf.gz"
    printf 'count\\tvalue\\npeople_files\\t%s\\nloci\\t%s\\nsamples\\t%s\\n' \\
        "\$(wc -l < list.txt)" \\
        "\$(bcftools view -H "${stem}.vcf.gz" | wc -l)" \\
        "\$(bcftools query -l "${stem}.vcf.gz" | wc -l)" > "${stem}_Merge_Counts.tsv"
    """
}

process STRCHIVE_TABLE {
    publishDir params.outdir, mode: 'copy'

    input:
    path loci_json

    output:
    path "STRchive_Loci.tsv", emit: table

    script:
    """
    python3 - "${loci_json}" > STRchive_Loci.tsv <<'PY'
import json, sys
cols = ["id", "gene", "chrom", "start_hg38", "stop_hg38", "motif_len",
        "benign_max", "intermediate_min", "intermediate_max",
        "pathogenic_min", "inheritance", "disease",
        "reference_motif_reference_orientation",
        "pathogenic_motif_reference_orientation"]
print("\\t".join(cols))
for r in json.load(open(sys.argv[1])):
    def v(k):
        x = r.get(k)
        if x is None or x == "":
            return "."
        if isinstance(x, list):
            return ",".join(str(y) for y in x) or "."
        return str(x).replace("\\t", " ")
    print("\\t".join(v(c) for c in cols))
PY
    """
}

process GENE_INHERITANCE_TABLE {
    publishDir params.outdir, mode: 'copy'

    input:
    path cache

    output:
    path "Gene_Inheritance.tsv", emit: table

    script:
    // PriVA's condition cache (hpo_condition_mechanism_cache.json.gz),
    // summed per gene: a flag is set when any retained condition of the
    // gene has it; scope review when any condition is kept for review
    """
    python3 - "${cache}" > Gene_Inheritance.tsv <<'PY'
import gzip, json, sys
p = sys.argv[1]
genes = json.load(gzip.open(p, "rt") if p.endswith(".gz") else open(p))["genes"]
modes = {"has_dominant": {"autosomal_dominant", "autosomal_dominant_maternal_imprinting"},
         "has_recessive": {"autosomal_recessive", "pseudoautosomal_recessive"},
         "has_x_linked_recessive": {"x_linked_recessive"},
         "has_x_linked_dominant": {"x_linked_dominant"},
         "has_y_linked": {"y_linked"}, "has_mitochondrial": {"mitochondrial"},
         "has_non_monogenic": {"polygenic", "digenic", "oligogenic"},
         "has_non_mendelian": {"non_mendelian"}}
mendelian = set().union(*[modes[k] for k in ["has_dominant", "has_recessive",
    "has_x_linked_recessive", "has_x_linked_dominant", "has_y_linked",
    "has_mitochondrial"]]) | {"x_linked"}
cols = ["gene_name"] + list(modes) + ["has_mendelian",
    "has_incomplete_penetrance", "has_complete_penetrance",
    "scope_review_required", "conditions"]
print("\\t".join(cols))
for gene, v in sorted(genes.items()):
    seen, pen, review, n = set(), set(), False, 0
    for c in (v.get("conditions") or {}).values():
        n += 1
        seen |= set((c.get("inheritance") or {}).get("modes") or [])
        pen |= set((c.get("penetrance") or {}).get("statuses") or [])
        review |= (c.get("priva_scope") or {}).get("decision") == "review"
    row = [gene] + ["yes" if seen & m else "no" for m in modes.values()]
    row += ["yes" if seen & mendelian else "no",
            "yes" if "incomplete" in pen else "no",
            "yes" if "complete" in pen else "no",
            "yes" if review else "no", str(n)]
    print("\\t".join(row))
PY
    """
}

