#!/usr/bin/env python3
"""Made-up inputs and expected results of the cohort workflows.

Three families (a trio, a quartet with an affected mother, a singleton
affected woman), eight SV records, four CNV records over two chromosome
files, and two repeat loci in one merged cohort file. Each record is
built to hit one rule:

  SV1  de novo deletion in a dominant gene, absent from gnomAD-SV:
       kept everywhere, PVS1 + PS2 + PM2, pathogenic
  SV2  deletion inherited from the unaffected father, gnomAD-SV AF 5%:
       dropped by the frequency filter (common_in_gnomad_sv)
  SV3  deletion homozygous in the unaffected sister: dropped by Filter B
  SV4  insertion outside every protein-coding transcript: Filter A
  SV5  breakend with its mate in a gene, singleton: kept, not assessed
       by gnomAD-SV, uncertain
  SV6  deletion carried only by an unaffected father: Filter B
  SV7  deletion in all three families: dropped as recurrent_in_cohort
  SV8  chrX duplication, hemizygous male proband, affected carrier
       mother: MATERNAL, PM4 + PM2, uncertain
  SV9  deletion whose only carrier call failed its own filter
       (TP_FILTER): read as missing, kept by no family
  SV10 deletion touching only a transcript Ensembl types
       nonsense_mediated_decay (Nirvana calls it mRNA): Filter A drops
       it with either source
  SV11 breakend whose own end touches no transcript; its other end is
       SV12 (named by MATEID; the ALT position is 10 bases off):
       Filter A keeps it by the other end (Nirvana source, and by the
       ALT position with the annotation file); unaffected carrier only
  SV12 the other end of SV11, inside GENEX: kept by Filter A
  SV13 deletion ending on the first base of GENEA's span, which
       Nirvana calls upstream only: the Nirvana source drops it, the
       annotation file keeps it (then Filter B: unaffected carrier)
  CNV1 de novo loss: AnnotSV 1.00 + 5A 0.45 = 1.45, pathogenic
  CNV2 gain from the affected mother, inside a benign entry of AnnotSV's
       benign layer above 5%: dropped by the population filter (before
       23 November 2026 it was classified: AnnotSV -1.00 + 5D 0 = benign)
  CNV3 loss with copy number 0 in the unaffected sister: Filter B
  CNV4 chrX loss, hemizygous male, carrier affected mother: 1.00
  CNV5 loss whose carrier has GT but no CN (as in merged files): GT
       decides, singleton, 1.00 + 5F 0, pathogenic
  HTT  40 repeats in the trio's proband (dominant): pathogenic; 30 in
       the singleton: uncertain (intermediate); 44 in the quartet's
       proband, but the call failed its own filter (FT): read as missing
  FMR1 60 repeats in the quartet's proband: between ranges, uncertain

The SV records also come with a made-up Nirvana JSON (Made_Up_SV.json.gz)
for Filter A's default source (user, 20 November 2026: "Yes, Nirvana
first"). Since 23 November 2026 it also lists population entries for the
population filter, which runs before STIX and drops a record above 5% in
any database:

  SV7  a gnomAD-SV deletion with the same place at 30%: dropped by the
       population filter (and still recurrent in the cohort)
  SV1  three entries that must not count: a common duplication (another
       type), a common deletion that failed gnomAD's own filter, and a
       common deletion covering half of the record
  SV8  a 1000 Genomes gain at 20% that covers half of the record: it
       does not count (AnnotSV's default: the entry covers the whole
       record)

The JSON is block-compressed, as Nirvana writes it, in small blocks: the
workflow indexes it and reads records by jumping to them. It also gives
SV8 two ClinVar entries: a likely benign gain of nearly the same span with
one star (BP6) and a pathogenic loss, which is another type.

Use: --write-fixture DIR, then --check-sv / --check-sv-annotation /
--check-cnv / --check-tr OUTDIR after the workflows ran.
"""
import csv
import gzip
import json
import os
import sys

PEOPLE = [  # family, person, father, mother, sex, affected
    ("FAM1", "F1_1", "F1_3", "F1_2", "2", "2"),
    ("FAM1", "F1_2", "0", "0", "2", "1"),
    ("FAM1", "F1_3", "0", "0", "1", "1"),
    ("FAM2", "F2_1", "F2_3", "F2_2", "1", "2"),
    ("FAM2", "F2_2", "0", "0", "2", "2"),
    ("FAM2", "F2_3", "0", "0", "1", "1"),
    ("FAM2", "F2_4", "F2_3", "F2_2", "2", "1"),
    ("FAM3", "F3_1", "0", "0", "2", "2"),
]
NAMES = [p[1] for p in PEOPLE]


def gts(**carriers):
    """Genotypes in sample order; everyone else 0/0 (0 for males on X)."""
    return [carriers.get(n, "0/0") for n in NAMES]


SV = [  # id, chrom, pos, alt, info, genotypes
    ("SV1", "chr1", 1500, "<DEL>", "SVTYPE=DEL;END=2500", gts(F1_1="0/1")),
    ("SV2", "chr1", 3000, "<DEL>", "SVTYPE=DEL;END=3500", gts(F1_1="0/1", F1_3="0/1")),
    ("SV3", "chr1", 4000, "<DEL>", "SVTYPE=DEL;END=4200", gts(F2_1="0/1", F2_4="1/1")),
    ("SV4", "chr1", 50000, "<INS>", "SVTYPE=INS;END=50001;SVLEN=300", gts(F1_1="0/1")),
    ("SV5", "chr1", 2000, "N[chrX:150000[", "SVTYPE=BND", gts(F3_1="0/1")),
    ("SV6", "chr1", 4500, "<DEL>", "SVTYPE=DEL;END=4800", gts(F2_3="0/1")),
    ("SV7", "chr1", 1200, "<DEL>", "SVTYPE=DEL;END=1300", gts(F1_1="0/1", F2_1="0/1", F3_1="0/1")),
    ("SV8", "chrX", 120000, "<DUP>", "SVTYPE=DUP;END=130000",
     gts(F1_3="0", F2_1="1", F2_2="0/1", F2_3="0")),
    # the proband's call failed its own filter: not a carrier
    ("SV9", "chr1", 2600, "<DEL>", "SVTYPE=DEL;END=2700", gts(F1_1="0/1:MinQUAL")),
    ("SV10", "chr1", 6500, "<DEL>", "SVTYPE=DEL;END=6600", gts(F1_3="0/1")),
    ("SV11", "chr1", 60000, "N[chrX:150030[", "SVTYPE=BND;MATEID=SV12", gts(F1_2="0/1")),
    ("SV12", "chrX", 150020, "]chr1:60000]N", "SVTYPE=BND;MATEID=SV11", gts(F1_2="0/1")),
    ("SV13", "chr1", 950, "<DEL>", "SVTYPE=DEL;END=1000", gts(F1_3="0/1")),
]
# Nirvana's transcripts for each SV record: (transcript, source,
# consequence). Nirvana types every one of these 'mRNA', T4 included.
NIRVANA = {
    "SV1": [("T1", "Ensembl", "coding_sequence_variant")],
    "SV2": [("T1", "Ensembl", "intron_variant")],
    "SV3": [("T1", "Ensembl", "intron_variant")],
    "SV4": [("NM_9", "RefSeq", "intron_variant")],
    "SV5": [("T1", "Ensembl", "transcript_variant")],
    "SV6": [("T1", "Ensembl", "intron_variant")],
    "SV7": [("T1", "Ensembl", "coding_sequence_variant")],
    "SV8": [("T3", "Ensembl", "intron_variant")],
    "SV9": [("T1", "Ensembl", "intron_variant")],
    "SV10": [("T4", "Ensembl", "intron_variant")],
    "SV11": [],
    "SV12": [("T3", "Ensembl", "intron_variant")],
    "SV13": [("T1", "Ensembl", "upstream_gene_variant")],
}
NIRVANA_TYPE = {"DEL": "deletion", "INS": "insertion", "DUP": "duplication",
                "BND": "translocation_breakend"}


def listed(name, chrom, begin, end, kind, af, mutual, share, **more):
    """One population entry as Nirvana lists it for a symbolic record."""
    entry = {"chromosome": chrom, "begin": begin, "end": end, "variantType": kind,
             "allAf": af, "allAn": 100000, "allAc": int(af * 100000),
             "reciprocalOverlap": mutual, "annotationOverlap": share}
    entry["id" if more.pop("onekg", False) else "variantId"] = name
    entry.update(more)
    return entry


NIRVANA_POPULATION = {
    "SV7": {"gnomad": [listed("gnomAD-SV_DEL_7", "1", 1201, 1300, "deletion", 0.3, 1, 1)]},
    "SV1": {"gnomad": [
        listed("gnomAD-SV_DUP_1", "1", 1501, 2500, "duplication", 0.5, 1, 1),
        listed("gnomAD-SV_DEL_1F", "1", 1501, 2500, "deletion", 0.6, 1, 1, failedFilter=True),
        listed("gnomAD-SV_DEL_1H", "1", 2001, 2500, "deletion", 0.5, 0.5, 1)]},
    "SV8": {"oneKg": [listed("esv8", "X", 125001, 200000, "copy_number_gain", 0.2, 0.07, 0.07,
                             onekg=True, allAn=5008, allAc=1002)],
            # ClinVar: a likely benign gain of nearly the same span, one star
            # (BP6); a pathogenic loss (another type) must not count
            "clinvar": [
                {"accession": "VCV000000008", "version": "1", "variantType": "copy_number_gain",
                 "begin": 120101, "end": 130000, "reciprocalOverlap": 0.99, "annotationOverlap": 1,
                 "classifications": {"germlineClassification": {
                     "classification": "Likely benign", "reviewStatus": "criteria provided, single submitter"}}},
                {"accession": "VCV000000009", "version": "1", "variantType": "copy_number_loss",
                 "begin": 120001, "end": 130000, "reciprocalOverlap": 1, "annotationOverlap": 1,
                 "classifications": {"germlineClassification": {
                     "classification": "Pathogenic", "reviewStatus": "reviewed by expert panel"}}}]},
}
CNV = [  # id, chrom, pos, alt, end, copy numbers (everyone else normal)
    ("CNV1", "chr1", 1000, "<DEL>", 4000, {"F1_1": 1}),
    ("CNV2", "chr1", 2000, "<DUP>", 3000, {"F2_1": 3, "F2_2": 3}),
    ("CNV3", "chr1", 4500, "<DEL>", 4900, {"F2_1": 1, "F2_4": 0}),
    ("CNV4", "chrX", 150000, "<DEL>", 160000, {"F2_1": 0, "F2_2": 1}),
    # as in merged cohort files: the carrier has GT but no CN
    ("CNV5", "chr1", 2500, "<DEL>", 2800, {"F3_1": "GT_only"}),
]
TR_COUNTS = {  # person: (HTT, FMR1)
    "F1_1": ("18/40", "30/31"), "F1_2": ("17/20", "29/30"), "F1_3": ("18/19", "30"),
    "F2_1": ("19/44", "60"), "F2_2": ("18/22", "31/32"), "F2_3": ("20/21", "29"),
    "F2_4": ("19/22", "30/32"), "F3_1": ("20/30", "28/30"),
}
GTF = [
    ("1", 1000, 5000, "G1", "T1", "GENEA", "protein_coding"),
    ("1", 20000, 30000, "G2", "T2", "GENEB", "lncRNA"),
    ("X", 100000, 200000, "G3", "T3", "GENEX", "protein_coding"),
    ("1", 6000, 8000, "G4", "T4", "GENEN", "nonsense_mediated_decay"),
]
HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">
##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of the other end">
"""


def write_block_gzip(path, data, block=300):
    """Block gzip (BGZF): gzip members that each record their own size, and
    an empty one at the end."""
    import struct
    import zlib
    with open(path, "wb") as o:
        for start in list(range(0, len(data), block)) + [None]:
            chunk = b"" if start is None else data[start:start + block]
            c = zlib.compressobj(6, zlib.DEFLATED, -15)
            body = c.compress(chunk) + c.flush()
            o.write(struct.pack("<4BI2BH2BHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, len(body) + 25))
            o.write(body + struct.pack("<II", zlib.crc32(chunk), len(chunk)))


def write_nirvana_json(path):
    """A made-up Nirvana JSON of Made_Up_SV.vcf, in the layout of
    Illumina Connected Annotations 3.25.1 (no samples section)."""
    header = {"annotator": "Illumina Connected Annotations 3.25.1",
              "creationTime": "2026-01-01 00:00:00", "genomeAssembly": "GRCh38",
              "schemaVersion": 6, "dataSources": [{"name": "Ensembl", "version": "115"}]}
    genes = {"T1": ("G1", "GENEA"), "T3": ("G3", "GENEX"), "T4": ("G4", "GENEN"),
             "NM_9": ("9", "GENEA")}
    dump = lambda o: json.dumps(o, separators=(",", ":"))
    lines = ['{"header":' + dump(header) + ',"positions":[']
    for n, (i, c, p, a, info, _g) in enumerate(SV):
        kv = dict(x.split("=", 1) for x in info.split(";"))
        pos = {"chromosome": c, "position": p, "id": i, "refAllele": "N",
               "altAlleles": [a], "filters": ["PASS"]}
        if "END" in kv and a.startswith("<"):
            pos["svEnd"] = int(kv["END"])
        txs = [{"transcript": tid, "source": src, "bioType": "mRNA",
                "consequence": [term], "geneId": genes[tid][0],
                "hgnc": genes[tid][1]} for tid, src, term in NIRVANA[i]]
        pos.update(NIRVANA_POPULATION.get(i, {}))
        pos["variants"] = [{"vid": i, "chromosome": c, "begin": p,
                            "end": int(kv.get("END", p)),
                            "variantType": NIRVANA_TYPE[kv["SVTYPE"]],
                            "transcripts": txs}]
        lines.append(dump(pos) + ("," if n < len(SV) - 1 else ""))
    lines += ['],"genes":[', dump({"name": "GENEA"}), "]}"]
    write_block_gzip(path, ("\n".join(lines) + "\n").encode("utf-8"))


def write_fixture(d):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "Made_Up_Cohort.ped"), "w") as o:
        o.write("#FamilyID\tIndividualID\tPaternalID\tMaternalID\tSex\tPhenotype\n")
        for p in PEOPLE:
            o.write("\t".join(p) + "\n")
    with open(os.path.join(d, "Made_Up.gtf"), "w") as o:
        for c, s, e, g, t, n, b in GTF:
            mane = ' tag "MANE_Select";' if b == "protein_coding" else ""
            o.write("%s\tens\ttranscript\t%d\t%d\t.\t+\t.\tgene_id \"%s\"; transcript_id \"%s\"; "
                    "gene_name \"%s\"; transcript_biotype \"%s\";%s\n" % (c, s, e, g, t, n, b, mane))
    with open(os.path.join(d, "Made_Up_SV.vcf"), "w") as o:
        o.write(HEADER + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                '##FORMAT=<ID=TP_FILTER,Number=1,Type=String,Description="Own FILTER">\n')
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(NAMES) + "\n")
        for i, c, p, a, info, g in SV:
            cells = [x if ":" in x else x + (":PASS" if "1" in x else ":.") for x in g]
            o.write("\t".join([c, str(p), i, "N", a, ".", "PASS", info, "GT:TP_FILTER"] + cells) + "\n")
    write_nirvana_json(os.path.join(d, "Made_Up_SV.json.gz"))
    with open(os.path.join(d, "Made_Up_Population.tsv"), "w") as o:
        o.write("variant_id\tgnomad_sv_status\tgnomad_sv_af\tgnomad_sv_an\tgnomad_sv_grpmax_af\t"
                "gnomad_sv_grpmax_an\tgnomad_sv_homozygotes\n")
        o.write("SV1\tno_match\t.\t.\t.\t.\t.\n")
        o.write("SV2\tmatched\t0.05\t100000\t0.06\t20000\t100\n")
        o.write("SV7\tmatched\t0.001\t100000\t0.002\t20000\t0\n")
        o.write("SV8\tno_match\t.\t.\t.\t.\t.\n")
    with open(os.path.join(d, "Made_Up_Criteria.tsv"), "w") as o:
        # PS1 and PM5 (29 November 2026): SV1 gets PM5, SV8 PS1; PP3 and BP4
        # (CADD-SV, the same day): SV8 gets PP3 (no PVS1, protein changed),
        # SV1 neither (PVS1 met)
        # and since privasv 0.17.0 the columns PriVA's hub reads (chrom and the
        # judgement columns): SV1 and SV2 a frameshift, SV8 a shorter
        # in-frame protein, all three LoF for sv_effect
        # and since privasv 0.29.0 the consequence terms, carried to the class
        # and ranking tables as they are
        o.write("variant_id\ttranscript_id\tgene_name\tpvs1\tpvs1_label\tpm4\tbp3\tps1\tpm5\tpp3\tbp4\t"
                "chrom\tmessage_state\ttree_frame\ttree_length\tstop_codon_state\tconsequence\t"
                "consequence_added_by_projection\n")
        o.write("SV1\tT1\tGENEA\t4\tPVS1\t0\t0\t0\t2\t0\t0\tchr1\tchanged\tframeshift\ttruncation\tnew\t"
                "frameshift_variant&coding_sequence_variant\tframeshift_variant\n")
        o.write("SV2\tT1\tGENEA\t4\tPVS1\t0\t0\t0\t0\t0\t0\tchr1\tchanged\tframeshift\ttruncation\tnew\t"
                "frameshift_variant\t.\n")
        o.write("SV8\tT3\tGENEX\t0\tnot_applicable\t2\t0\t3\t0\t1\t0\tchrX\tchanged\tin_frame\ttruncation\tkept\t"
                "inframe_deletion\t.\n")
    # PriVA's hub reads three more of PriVA's files: the HGNC table, the hg19
    # ClinGen dosage table and the LOEUF table (made-up ones here)
    with open(os.path.join(d, "Made_Up_HGNC.tsv"), "w") as o:
        o.write("hgnc_id\tsymbol\nHGNC:1\tGENEA\nHGNC:2\tGENEX\n")
    with open(os.path.join(d, "Made_Up_ClinGen.tsv"), "w") as o:
        o.write("#Gene Symbol\tHaploinsufficiency Score\n")
    with open(os.path.join(d, "Made_Up_LOEUF.tsv"), "w") as o:
        o.write("#gene\tcanonical\toe_lof_upper\nGENEA\ttrue\t0.9\n")
    cache = {"_meta": {"schema_version": "1.2"}, "genes": {
        "GENEA": {"conditions": {"C1": {"inheritance": {"modes": ["autosomal_dominant"]},
                                        "penetrance": {"statuses": []},
                                        "priva_scope": {"decision": "include"}}}},
        "GENEX": {"conditions": {"C2": {"inheritance": {"modes": ["x_linked_recessive"]},
                                        "penetrance": {"statuses": []},
                                        "priva_scope": {"decision": "include"}}}}}}
    with gzip.open(os.path.join(d, "Made_Up_Condition_Cache.json.gz"), "wt") as o:
        json.dump(cache, o)
    sex = {p[1]: p[4] for p in PEOPLE}
    for chrom in ("chr1", "chrX"):
        with gzip.open(os.path.join(d, "Made_Up_CNV_%s.vcf.gz" % chrom), "wt") as o:
            o.write(HEADER + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                    '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">\n')
            o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(NAMES) + "\n")
            for i, c, p, a, e, cn in CNV:
                if c != chrom:
                    continue
                cells = []
                for n in NAMES:
                    normal = 1 if (c == "chrX" and sex[n] == "1") else 2
                    v = cn.get(n, normal)
                    if v == "GT_only":
                        cells.append("0/1:.")
                    else:
                        cells.append("%s:%d" % ("./." if v != normal else "0/0", v))
                o.write("\t".join([c, str(p), i, "N", a, ".", "PASS",
                                   "SVTYPE=%s;END=%d" % (a.strip("<>"), e), "GT:CN"] + cells) + "\n")
    with gzip.open(os.path.join(d, "Made_Up_TR_Cohort.vcf.gz"), "wt") as o:
        o.write('##fileformat=VCFv4.1\n##contig=<ID=chr4,length=190214555>\n'
                '##contig=<ID=chrX,length=156040895>\n'
                '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
                '##INFO=<ID=REPID,Number=1,Type=String,Description="Repeat id">\n'
                '##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                '##FORMAT=<ID=REPCN,Number=1,Type=String,Description="Repeat counts">\n'
                '##FORMAT=<ID=FT,Number=1,Type=String,Description="Call filter">\n')
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(TR_COUNTS) + "\n")
        # the record's FILTER of a merged file joins every person's filter
        o.write("chr4\t3074877\t.\tC\t.\t.\tLowDepth\tEND=3074940;REPID=HTT;RU=CAG\tGT:REPCN:FT\t" + "\t".join(
            "./.:%s:%s" % (v[0], "LowDepth" if n == "F2_1" else "PASS") for n, v in TR_COUNTS.items()) + "\n")
        o.write("chrX\t147912051\t.\tC\t.\t.\tPASS\tEND=147912110;REPID=FMR1;RU=CGG\tGT:REPCN\t" + "\t".join(
            "./.:%s" % v[1] for v in TR_COUNTS.values()) + "\n")
    loci = [
        dict(id="HD_HTT", gene="HTT", chrom="chr4", start_hg38=3074876, stop_hg38=3074940, motif_len=3,
             benign_max=26, intermediate_min=27, intermediate_max=35, pathogenic_min=36,
             inheritance=["AD"], disease="Huntington disease"),
        dict(id="FXS_FMR1", gene="FMR1", chrom="chrX", start_hg38=147912050, stop_hg38=147912110,
             motif_len=3, benign_max=44, intermediate_min=45, intermediate_max=54, pathogenic_min=200,
             inheritance=["XD"], disease="Fragile X syndrome"),
    ]
    for l in loci:
        motif = "CAG" if l["gene"] == "HTT" else "CGG"
        l["reference_motif_reference_orientation"] = [motif]
        l["pathogenic_motif_reference_orientation"] = [motif]
    with open(os.path.join(d, "Made_Up_STRchive_Loci.json"), "w") as o:
        json.dump(loci, o)
    write_stix_stand_in(d)
    write_stix_truth(d)


STIX_STAND_IN = r"""#!/usr/bin/env python3
# Stand-in for stix -f -v in the tests. SV8 has evidence in half of 100
# samples: 30 with 1 read, 20 with 4 (common at 1 read, not at 5). The
# truth-check sites T1 and T2 have 4 samples. Every other record has no
# evidence (breakends are never sent). An index folder with a file named
# part (a part of a sample set) answers for that part: 60 and 40 samples,
# the read counts of the long-read samples (names end in .lr), and for
# SV1 evidence in two samples of one person.
import os
import sys
a = sys.argv[1:]
vcf = a[a.index("-f") + 1]
part = os.path.join(a[a.index("-i") + 1], "part")
PART = open(part).read().strip() if os.path.exists(part) else None
SV8 = ["R%d|1" % i for i in range(30)] + ["R%d|4" % i for i in range(30, 50)]
DEPTH = {"SV8": (100, SV8), "T1": (4, ["S1|6"]),
         "T2": (4, ["S1|5", "S2|3", "S3|7", "S4|1"])}
for line in open(vcf):
    if line.startswith("##"):
        sys.stdout.write(line)
        continue
    if line.startswith("#"):
        for k in ("STIX_ZERO", "STIX_ONE", "STIX_ONE_MIN_READS"):
            sys.stdout.write('##INFO=<ID=%s,Number=1,Type=Integer,Description="x">\n' % k)
        sys.stdout.write('##INFO=<ID=STIX_SAMPLE_DEPTH,Number=.,Type=String,Description="x">\n')
        sys.stdout.write(line)
        continue
    f = line.rstrip("\n").split("\t")
    n, d = DEPTH.get(f[2], (100, []))
    if PART == "00":
        n, d = 60, {"SV8": ["L%d.lr|9" % i for i in range(8)] + ["Q.lr|2"], "SV1": ["M1.lr|6", "M2.lr|8"]}.get(f[2], [])
    if PART == "01":
        n, d = 40, {"SV8": ["L%d.lr|7" % i for i in range(60, 63)]}.get(f[2], [])
    f[7] += ";STIX_ZERO=%d;STIX_ONE=%d;STIX_ONE_MIN_READS=1" % (n - len(d), len(d))
    if d:
        f[7] += ";STIX_SAMPLE_DEPTH=" + ",".join(d)
    sys.stdout.write("\t".join(f) + "\n")
"""


def write_stix_truth(d):
    """Made-up truth check: 4 indexed samples; T1 rare (AF 0.001) in S1,
    T2 common (AF 0.2) in S1-S3, T3 a breakend (not checked)."""
    with open(os.path.join(d, "stix_truth_samples.tsv"), "w") as o:
        o.write("Sample\tPopulation\tSuper_Population\tAlt_File\tCram_Url\n")
        for n in ("S1", "S2", "S3", "S4"):
            o.write("%s\tPOP\tSUP\t%s.bed.gz\tnone\n" % (n, n))
    with open(os.path.join(d, "stix_truth.vcf"), "w") as o:
        o.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n'
                '##FILTER=<ID=PASS,Description="All filters passed">\n'
                '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="x">\n'
                '##INFO=<ID=END,Number=1,Type=Integer,Description="x">\n'
                '##INFO=<ID=AF,Number=A,Type=Float,Description="x">\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="x">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tS5\n")
        o.write("chr1\t1000\tT1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;AF=0.001\tGT\t0/1\t0/0\t0/0\t0/0\t1/1\n")
        o.write("chr1\t5000\tT2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5800;AF=0.2\tGT\t0/1\t0/1\t1/1\t0/0\t0/0\n")
        o.write("chr1\t9000\tT3\tN\tN[chr2:100[\t.\tPASS\tSVTYPE=BND;AF=0.5\tGT\t0/1\t0/0\t0/0\t0/0\t0/0\n")


def write_stix_stand_in(d):
    os.makedirs(os.path.join(d, "stand_in_bin"), exist_ok=True)
    os.makedirs(os.path.join(d, "stix_index"), exist_ok=True)
    open(os.path.join(d, "stix_index", "made_up"), "w").close()
    os.makedirs(os.path.join(d, "beds"), exist_ok=True)
    open(os.path.join(d, "beds", "made_up.bed.gz"), "w").close()
    open(os.path.join(d, "stix_samples.ped.db"), "w").close()
    # two parts of one made-up long-read set, the first without write
    # permission (copied by stix-run); its evidence sits beside it
    for part in ("00", "01"):
        os.makedirs(os.path.join(d, "long_index_" + part), exist_ok=True)
        with open(os.path.join(d, "long_index_" + part, "part"), "w") as o:
            o.write(part + "\n")
        os.makedirs(os.path.join(d, "long_beds_" + part), exist_ok=True)
        open(os.path.join(d, "long_beds_" + part, "made_up.bed.gz"), "w").close()
        open(os.path.join(d, "long_%s.ped.db" % part), "w").close()
    os.chmod(os.path.join(d, "long_index_00", "part"), 0o444)
    with open(os.path.join(d, "long_people.tsv"), "w") as o:
        # 100 samples: L0 to L56, Q, M1 and M2 in part 00, L60 to L99 in
        # part 01; M1 and M2 are one person, L5 is a relative that does not
        # count: 98 people
        o.write("sample\tperson\tcounted\n")
        for i in list(range(57)) + list(range(60, 100)):
            o.write("L%d.lr\tPL%d\t%s\n" % (i, i, "no" if i == 5 else "yes"))
        o.write("Q.lr\tPQ\tyes\nM1.lr\tPM\tyes\nM2.lr\tPM\tyes\n")
    with open(os.path.join(d, "stix_sets.tsv"), "w") as o:
        o.write("set\trole\tmin_reads\ttypes\tpeople\tpart\tindex\tevidence\tevidence_name\tdatabase\tsample_column\tslop\tcopy_index\n")
        for part, copy in (("00", "yes"), ("01", "no")):
            o.write("long\treport\t5\tDEL,DUP,INV,INS\t%s\t%s\t%s\t%s\tlong_beds_%s\t%s\tSample\t100\t%s\n" % (
                os.path.join(d, "long_people.tsv"), part, os.path.join(d, "long_index_" + part),
                os.path.join(d, "long_beds_" + part), part, os.path.join(d, "long_%s.ped.db" % part), copy))
    tool = os.path.join(d, "stand_in_bin", "stix")
    with open(tool, "w") as o:
        o.write(STIX_STAND_IN)
    os.chmod(tool, 0o755)


def open_text(out, name):
    with open(os.path.join(out, name)) as h:
        return h.read()


def table(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def counts(path):
    return {r["count"]: r["value"] for r in table(path)}


def check_sv(out):
    """Filter A from Nirvana (the default source)."""
    a = counts(os.path.join(out, "Made_Up_SV_Filter_A_Counts.tsv"))
    assert a["overlap_source"] == "nirvana" and a["records_read"] == "13", a
    assert (a["kept_coding_overlap"], a["kept_other_end_overlap"], a["dropped"]) == ("9", "1", "3"), a
    assert a["breakend_other_end_by_mate_id"] == "2", a
    assert a["breakend_other_end_not_a_record"] == "1", a
    fa = {r["variant_id"]: r for r in table(os.path.join(out, "Made_Up_SV_Filter_A.tsv.gz"))}
    assert fa["SV10"]["filter_a"] == "dropped_no_coding_overlap", fa["SV10"]
    assert fa["SV13"]["filter_a"] == "dropped_no_coding_overlap", fa["SV13"]
    assert fa["SV4"]["filter_a"] == "dropped_no_coding_overlap", fa["SV4"]
    assert (fa["SV11"]["filter_a"], fa["SV11"]["other_end_touches_protein_coding"]) == \
        ("kept_other_end_overlap", "yes"), fa["SV11"]
    assert fa["SV5"]["other_end_touches_protein_coding"] == "not_a_record", fa["SV5"]
    with open(os.path.join(out, "Protein_Coding_Transcripts.txt")) as h:
        assert h.read().split() == ["T1", "T3"]
    # the filter counted the JSON's own transcript entries
    assert fa["SV10"]["protein_coding_transcripts"] == "0", fa["SV10"]
    assert fa["SV1"]["protein_coding_transcripts"] == "1", fa["SV1"]
    ix = counts(os.path.join(out, "Made_Up_SV_Nirvana_Index_Counts.tsv"))
    assert ix["records"] == "13" and ix["genes"] == "1", ix
    index = table(os.path.join(out, "Made_Up_SV_Nirvana_Index.tsv.gz"))
    assert [r["section"] for r in index].count("position") == 13, index
    check_after_filter_a(out, no_affected_carrier="3")
    print("sv_workflow: Filter A from Nirvana; expected filters, criteria and classes")


def check_sv_annotation(out):
    """Filter A from the annotation file (--filter_a_source annotation)."""
    a = counts(os.path.join(out, "Made_Up_SV_Filter_A_Counts.tsv"))
    assert a["overlap_source"] == "annotation_file" and a["records_read"] == "13", a
    assert a["dropped"] == "2", a
    check_after_filter_a(out, no_affected_carrier="4", nirvana=False)
    print("sv_workflow: Filter A from the annotation file; same classes")


def check_sv_stix_set_filters(out):
    """A set with the role filter and --frequency_test value: 10 of 98
    people is an allele frequency of 5.24%, above 5%; STIX was asked only
    about the records the population filter kept."""
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["stix_long_role"] == "filter" and f["stix_frequency_unit"] == "alleles", f
    assert f["stix_test"] == "value" and f["decide_by"] == "stix", f
    assert f.get("dropped:common_in_stix_long") == "1", f
    rows = {r["variant_id"]: r for r in table(os.path.join(out, "Made_Up_SV_Frequency.tsv.gz"))}
    assert rows["SV8"]["frequency_basis"] == "common_in_stix_long", rows["SV8"]
    # SV2 and SV7 were dropped before STIX: they have no row here
    assert set(rows) == {"SV1", "SV5", "SV8"}, rows.keys()
    assert rows["SV1"]["stix_long_status"] == "assessed", rows["SV1"]
    # the set's file holds the two records sent (SV1, SV8), not the two
    # deletions dropped before STIX
    assert f["stix_long_records_in_file"] == "2", f
    print("sv_workflow with a filtering STIX set: dropped above 5% as an allele frequency")


def check_sv_stix_binomial(out):
    """The same set with the binomial test (the default): 10 of 98 people
    is above the limit's 9.75% of people, but well within chance, so the
    record stays; the test's numbers are in the pooled columns."""
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["stix_test"] == "binomial" and f["stix_alpha"] == "0.01", f
    assert "dropped:common_in_stix_long" not in f and f["kept"] == "3", f
    rows = {r["variant_id"]: r for r in table(os.path.join(out, "Made_Up_SV_Frequency.tsv.gz"))}
    r = rows["SV8"]
    assert (r["stix_pooled_sets"], r["stix_pooled_people"], r["stix_pooled_people_with_evidence"]) == \
        ("long", "98", "10"), r
    assert 0.3 < float(r["stix_pooled_p_above_limit"]) < 0.7, r
    assert r["frequency_verdict"] == "kept", r
    # each record's type, size and notation, for the class step (privasv 0.27.0)
    facts = lambda x: (x["record_type"], x["record_size"], x["record_notation"])
    assert facts(r) == ("DUP", "10000", "symbolic"), r
    assert facts(rows["SV5"]) == ("BND", ".", "breakend"), rows["SV5"]
    # a symbolic record STIX assessed: PM2, BA1, BS1 and BS2 read STIX, in people;
    # 10 of 98 people is within chance at 9.75% of people, so no BA1
    cls = [x for x in table(os.path.join(out, "Made_Up_SV_SV_Class.tsv")) if x["variant_id"] == "SV8"]
    assert cls and all(x["frequency_source"] == "stix" and "10 of 98 people" in x["notes"] for x in cls), cls
    assert all(x["BA1"] == "0" for x in cls), cls
    c = counts(os.path.join(out, "Made_Up_SV_SV_Class_Counts.tsv"))
    assert c.get("records_by_frequency_source:stix", "0") != "0", c
    print("sv_workflow with a filtering STIX set and the binomial test: 10 of 98 people is within chance; "
          "the class reads STIX")


def check_sv_stix_people(out):
    """The same set compared as a share of people with a limit of 11%:
    10 of 98 people (10.2%) is below it."""
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["stix_frequency_unit"] == "people" and "dropped:common_in_stix_long" not in f, f
    print("sv_workflow with STIX compared as a share of people: kept below the limit")


def check_population_filter(out, nirvana):
    """The population filter: SV2 by gnomAD-SV through the ready table
    (a group at 6% of 20,000 alleles: far beyond chance at 5%); with the
    JSON's entries also SV7."""
    p = counts(os.path.join(out, "Made_Up_SV_Population_Filter_Counts.tsv"))
    rows = {r["variant_id"]: r for r in table(os.path.join(out, "Made_Up_SV_Population_Filter.tsv.gz"))}
    assert set(rows) == {"SV1", "SV2", "SV5", "SV7", "SV8"}, rows.keys()
    assert p["max_af"] == "0.05" and p["min_record_share"] == "1" and p["reciprocal"] == "no", p
    assert p["test"] == "binomial" and p["alpha"] == "0.01", p
    assert (rows["SV2"]["population_verdict"], rows["SV2"]["population_basis"]) == \
        ("dropped", "common_in:annotsv_gnomad_sv"), rows["SV2"]
    assert rows["SV2"]["population_max_af"] == "0.060000", rows["SV2"]
    assert rows["SV5"]["population_basis"] == "no_source", rows["SV5"]
    dropped = {"SV2"}
    if nirvana:
        assert rows["SV7"]["population_basis"] == "common_in:nirvana_gnomad_sv", rows["SV7"]
        assert rows["SV7"]["paf_nirvana_gnomad_sv"] == "0.300000", rows["SV7"]
        # SV1: another type, a failed filter and half the record do not count
        assert rows["SV1"]["population_verdict"] == "kept", rows["SV1"]
        assert rows["SV1"]["paf_nirvana_gnomad_sv"] == ".", rows["SV1"]
        assert rows["SV1"]["population_failed_filter_max_af"] == "0.600000", rows["SV1"]
        assert p["kept_though_above_limit_at_a_site_that_failed_its_filter"] == "1", p
        dropped.add("SV7")
        # SV8: the common gain covers half of the record only
        assert rows["SV8"]["population_verdict"] == "kept", rows["SV8"]
        assert p["entries_not_covering_the_record:nirvana_onekg_sv"] == "1", p
        assert p["nirvana_values_given"] == "yes" and p["nirvana_records_read"] == "5", p
        assert float(rows["SV7"]["population_min_p"]) < 1e-10, rows["SV7"]
    else:
        assert p["nirvana_values_given"] == "no", p
    assert {i for i, r in rows.items() if r["population_verdict"] == "dropped"} == dropped, rows
    with open(os.path.join(out, "Made_Up_SV_Population_Filter_Kept_IDs.txt")) as h:
        assert set(h.read().split()) == set(rows) - dropped
    assert p["dropped"] == str(len(dropped)), p


def check_after_filter_a(out, no_affected_carrier, nirvana=True):
    b = counts(os.path.join(out, "Made_Up_SV_Filter_B_Counts.tsv"))
    assert b["kept_records"] == "5", b
    assert b["dropped_no_affected_carrier"] == no_affected_carrier, b
    assert b["dropped_unaffected_hom_or_hemi"] == "1", b
    assert b["carrier_calls_failed_filter_read_as_missing"] == "1", b
    check_population_filter(out, nirvana)
    # after STIX only STIX decides: the records the population filter kept
    # each get a row, and without STIX none is dropped
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    kept = {"SV1", "SV5", "SV8"} if nirvana else {"SV1", "SV5", "SV7", "SV8"}
    assert f["kept"] == str(len(kept)) and not [k for k in f if k.startswith("dropped:")], f
    assert f["population_filter_table_given"] == "yes" and f["decide_by"] == "stix", f
    freq = {r["variant_id"]: r for r in table(os.path.join(out, "Made_Up_SV_Frequency.tsv.gz"))}
    assert set(freq) == kept, freq.keys()
    assert (freq["SV1"]["population_basis"], freq["SV1"]["frequency_verdict"]) == ("no_source", "kept"), freq["SV1"]
    rows = {(r["variant_id"], r["family"]): r for r in table(os.path.join(out, "Made_Up_SV_SV_Class.tsv"))}
    if not nirvana:
        # SV7 (three families) is no longer dropped as recurrent: the
        # cohort's families are reported, not judged
        assert freq["SV7"]["cohort_families_with_record"] == "3", freq["SV7"]
        assert {k[0] for k in rows} == {"SV1", "SV5", "SV7", "SV8"}, rows.keys()
        rows = {k: r for k, r in rows.items() if k[0] != "SV7"}
    assert set(rows) == {("SV1", "FAM1"), ("SV5", "FAM3"), ("SV8", "FAM2")}, rows.keys()
    sv1 = rows[("SV1", "FAM1")]
    # the conditions that decided each row, from the mechanism hub (privasv 0.21.0; user, 30 November 2026)
    assert (sv1["variant_condition_ids"], sv1["variant_condition_histories"]) == ("C1", "C1|UNRESOLVED|dominant|"), sv1
    assert sv1["class"] == "Pathogenic" and sv1["source"] == "DENOVO", sv1
    assert set(sv1["criteria"].split(";")) == {"PVS1", "PS2", "PM2", "PM5"}, sv1["criteria"]
    assert (sv1["PS1"], sv1["PM5"], sv1["PP3"], sv1["BP4"]) == ("0", "2", "0", "0"), sv1
    # the consequence terms of the criteria row (privasv 0.29.0), beside sv_effect, not in its place
    assert (sv1["consequence"], sv1["consequence_added_by_projection"], sv1["sv_effect"]) == \
        ("frameshift_variant&coding_sequence_variant", "frameshift_variant", "LoF"), sv1
    assert rows[("SV5", "FAM3")]["class"] == "Uncertain significance"
    sv8 = rows[("SV8", "FAM2")]
    # with the JSON, SV8 matches a likely benign ClinVar gain with one star
    # PS1 and PP3 from its criteria row; its own ClinVar entry (likely
    # benign, one star) does not clear PS1
    assert sv8["source"] == "MATERNAL" and sv8["criteria"] == (
        "PS1;PM2;PM4;PP3;BP6" if nirvana else "PS1;PM2;PM4;PP3"), sv8
    assert (sv8["PS1"], sv8["PM5"], sv8["PP3"], sv8["BP4"]) == ("3", "0", "1", "0"), sv8
    if nirvana:
        cv = {r["variant_id"]: r for r in table(os.path.join(out, "Made_Up_SV_ClinVar_Criteria.tsv"))}
        assert (cv["SV8"]["clinvar_match"], cv["SV8"]["clinvar_entries"], cv["SV8"]["BP6"], cv["SV8"]["PS3"]) == \
            ("VCV000000008.1", "2", "1", "0"), cv["SV8"]
        assert cv["SV1"]["clinvar_entries_matched"] == "0", cv["SV1"]
        # the ranking per family, over the classed records
        ranked = table(os.path.join(out, "SV_SV_Ranked.tsv"))
        assert {(r["family"], r["variant_id"], r["family_rank"]) for r in ranked} == \
            {("FAM1", "SV1", "1"), ("FAM2", "SV8", "1"), ("FAM3", "SV5", "1")}, ranked
        first = [r for r in ranked if r["variant_id"] == "SV1"][0]
        # PriVA's sort index (privasv 0.21.0): the posterior times its factors, the pext factor among them
        assert (first["posterior"], first["sort_index"], first["pext_sort_index"], first["sv_effect"]) == \
            ("0.9997", "0.999700", "1.0000", "LoF"), first
        assert first["consequence"] == "frameshift_variant&coding_sequence_variant", first
        assert "candidate_tier" not in first and not os.path.exists(os.path.join(out, "SV_SV_Candidates.tsv")), first
        # this workflow starts from a made-up criteria table, so no expression step runs and the ranking has no
        # pext; the pext factor and its join (record and transcript) are checked by rank.rs's unit tests, and the
        # join on the 29 November cohort outputs (146,433 of 146,433 criteria rows found in the expression tables)
        rc = counts(os.path.join(out, "SV_SV_Rank_Counts.tsv"))
        assert (rc["pext_column"], rc["transcript_rows_with_an_expression_value"], rc["rows_with_a_loss_effect"]) == \
            (".", "0", "2"), rc
        # one prioritized table per family: that family's rows of the ranked table, in rank order
        per_family = os.path.join(out, "SV_SV_Prioritized_Per_Family")
        assert sorted(os.listdir(per_family)) == [
            "FAM1_SV_Prioritized.tsv", "FAM2_SV_Prioritized.tsv", "FAM3_SV_Prioritized.tsv"], os.listdir(per_family)
        for fam in ("FAM1", "FAM2", "FAM3"):
            own = table(os.path.join(per_family, fam + "_SV_Prioritized.tsv"))
            assert own == [r for r in ranked if r["family"] == fam], (fam, own)
    # one strong (PS1), two moderate criteria and PP3: likely pathogenic,
    # with or without BP6
    assert sv8["class"] == "Likely pathogenic", sv8


def check_sv_stix(out):
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["stix_records_in_file"] != "0", f
    assert "stix_insertions_not_used" in f, f
    assert f.get("dropped:common_in_stix") == "1", f
    rows = {(r["variant_id"], r["family"]) for r in table(os.path.join(out, "Made_Up_SV_SV_Class.tsv"))}
    assert rows == {("SV1", "FAM1"), ("SV5", "FAM3")}, rows
    print("sv_workflow with STIX: the duplication common in STIX was dropped")


def check_sv_stix_sets(out):
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["stix_long_role"] == "report" and f["stix_long_min_reads"] == "5", f
    # 100 samples, minus the relative, with M1 and M2 as one person
    assert f["stix_long_people"] == "98", f
    rows = {r["variant_id"]: r for r in table(os.path.join(out, "Made_Up_SV_Frequency.tsv.gz"))}
    r = rows["SV8"]
    # 8 samples with 9 reads (one is the relative L5) and 3 with 7; Q has 2
    assert r["stix_long_people_with_evidence"] == "10", r
    assert r["stix_long_status"] == "assessed" and r["stix_long_share"] == "0.1020", r
    # as an allele frequency: 1 - sqrt(1 - 10/98)
    assert r["stix_long_allele_frequency"] == "0.0524", r
    # the chance of 10 or more of 98 people if the allele frequency were the
    # limit of 5% (9.75% of people): about one half
    assert 0.3 < float(r["stix_long_p_above_limit"]) < 0.7, r
    assert rows["SV1"]["stix_allele_frequency"] == "0.0000", rows["SV1"]
    # two samples of one person are one person
    assert rows["SV1"]["stix_long_people_with_evidence"] == "1", rows["SV1"]
    # nothing the long-read set shows drops a record
    assert "common_in_stix_long" not in open_text(out, "Made_Up_SV_Frequency_Counts.tsv"), f
    m = counts(os.path.join(out, "Made_Up_SV_long_STIX_Merge_Counts.tsv"))
    assert m["parts"] == "2" and m["samples_in_all_parts"] == "100", m
    print("sv_workflow with STIX sets: two parts joined, people counted once, report only")


def check_sv_stix_reads(out):
    f = counts(os.path.join(out, "Made_Up_SV_Frequency_Counts.tsv"))
    assert f["stix_min_reads"] == "5" and "dropped:common_in_stix" not in f, f
    rows = {(r["variant_id"], r["family"]) for r in table(os.path.join(out, "Made_Up_SV_SV_Class.tsv"))}
    assert ("SV8", "FAM2") in rows, rows
    print("sv_workflow with STIX at 5 reads: the duplication is no longer common")


def check_stix_truth(out):
    rows = {(r["sv_type"], r["size_class"], r["min_reads"]): r
            for r in table(os.path.join(out, "Made_Up_Truth_STIX_Check.tsv"))}
    one, two = rows[("all", "all", "1")], rows[("all", "all", "2")]
    assert (one["sites"], one["carrier_calls"], one["carrier_calls_with_evidence"]) == ("2", "4", "4"), one
    assert (one["noncarrier_calls"], one["noncarrier_calls_with_evidence"]) == ("4", "1"), one
    assert two["noncarrier_calls_with_evidence"] == "0", two
    assert (two["truth_common_called_common"], two["truth_rare_called_common"]) == ("1", "1"), two
    assert ("DEL", "500-4999", "1") in rows, rows.keys()
    c = counts(os.path.join(out, "Made_Up_Truth_STIX_Check_Counts.tsv"))
    assert c["truth_records_read"] == "2" and c["truth_samples"] == "4", c
    print("stix_check: expected evidence and frequency-rule counts")


def check_cnv(out):
    rows = {r["variant_id"]: r for r in table(os.path.join(out, "TruPath_127_CNV_Cohort_CNV_Class.tsv"))}
    assert set(rows) == {"CNV1", "CNV4", "CNV5"}, rows.keys()
    pop = {r["variant_id"]: r for r in table(os.path.join(out, "TruPath_127_CNV_Cohort_Population_Filter.tsv.gz"))}
    assert set(pop) == {"CNV1", "CNV2", "CNV4", "CNV5"}, pop.keys()
    assert pop["CNV2"]["population_basis"] == "common_in:annotsv_benign", pop["CNV2"]
    assert float(pop["CNV2"]["paf_annotsv_benign"]) > 0.05, pop["CNV2"]
    assert all(pop[i]["population_verdict"] == "kept" for i in ("CNV1", "CNV4", "CNV5")), pop
    freq = {r["variant_id"]: r for r in table(os.path.join(out, "TruPath_127_CNV_Cohort_Frequency.tsv.gz"))}
    assert freq["CNV2"]["frequency_basis"] == "common_in_databases", freq["CNV2"]
    assert rows["CNV5"]["class"] == "Pathogenic", rows["CNV5"]
    assert (rows["CNV1"]["section5_categories"], rows["CNV1"]["total_points"], rows["CNV1"]["class"]) == \
        ("5A", "1.45", "Pathogenic"), rows["CNV1"]
    assert rows["CNV4"]["class"] == "Pathogenic", rows["CNV4"]
    b = counts(os.path.join(out, "TruPath_127_CNV_Cohort_Filter_B_Counts.tsv"))
    assert b["dropped_unaffected_hom_or_hemi"] == "1", b
    # one prioritized table per family (privasv 0.26.0): every class row once, pathogenic rows first
    fam_dir = os.path.join(out, "TruPath_127_CNV_Cohort_CNV_Prioritized_Per_Family")
    fam_rows = [r for x in sorted(os.listdir(fam_dir)) for r in table(os.path.join(fam_dir, x))]
    assert sorted(r["variant_id"] + r["family"] for r in fam_rows) == \
        sorted(r["variant_id"] + r["family"] for r in table(os.path.join(out, "TruPath_127_CNV_Cohort_CNV_Class.tsv")))
    assert all(r["family_rank"] for r in fam_rows), fam_rows
    print("cnv_workflow: expected section 5 points, classes and per-family tables")


def check_cnv_stix_sets(out):
    rows = table(os.path.join(out, "TruPath_127_CNV_Cohort_Frequency.tsv.gz"))
    # CNV2 was dropped by the population filter, so STIX was not asked
    sent = [r for r in rows if r["variant_id"] != "CNV2"]
    assert len(sent) == 3 and all((r["stix_long_status"], r["stix_long_people"],
                                   r["stix_long_people_with_evidence"]) == ("assessed", "98", "0") for r in sent), rows
    assert [r["stix_long_status"] for r in rows if r["variant_id"] == "CNV2"] == ["not_assessed"], rows
    print("cnv_workflow with STIX sets: the set's columns are there, the classes are the same")


def check_tr(out):
    rows = {(r["gene"], r["family"]): r for r in table(os.path.join(out, "Made_Up_TR_Cohort_TR_Class.tsv"))}
    counts = {r["count"]: r["value"] for r in table(os.path.join(out, "Made_Up_TR_Cohort_TR_Class_Counts.tsv"))}
    assert counts["calls_failed_their_filter_read_as_missing"] == "1", counts
    assert rows[("HTT", "FAM1")]["class"] == "Pathogenic", rows
    assert rows[("HTT", "FAM3")]["class"] == "Uncertain significance", rows
    assert rows[("FMR1", "FAM2")]["proband_allele_status"] == "between_ranges", rows
    assert len(rows) == 3, rows.keys()
    # one prioritized table per family (privasv 0.26.0): family_rank first, the family's rows by class
    fam_dir = os.path.join(out, "Made_Up_TR_Cohort_TR_Prioritized_Per_Family")
    files = sorted(os.listdir(fam_dir))
    assert files == ["FAM1_TR_Prioritized.tsv", "FAM2_TR_Prioritized.tsv", "FAM3_TR_Prioritized.tsv"], files
    fam1 = table(os.path.join(fam_dir, "FAM1_TR_Prioritized.tsv"))
    assert fam1[0]["family_rank"] == "1" and fam1[0]["class"] == "Pathogenic" and fam1[0]["gene"] == "HTT", fam1
    assert sum(len(table(os.path.join(fam_dir, x))) for x in files) == len(rows)
    print("tr_workflow: expected STRchive classes and per-family tables")


def main():
    a = sys.argv[1:]
    if a[:1] == ["--write-fixture"]:
        write_fixture(a[1])
    elif a[:1] == ["--check-sv"]:
        check_sv(a[1])
    elif a[:1] == ["--check-sv-annotation"]:
        check_sv_annotation(a[1])
    elif a[:1] == ["--check-sv-stix-binomial"]:
        check_sv_stix_binomial(a[1])
    elif a[:1] == ["--check-sv-stix-set-filters"]:
        check_sv_stix_set_filters(a[1])
    elif a[:1] == ["--check-sv-stix-people"]:
        check_sv_stix_people(a[1])
    elif a[:1] == ["--check-sv-stix"]:
        check_sv_stix(a[1])
    elif a[:1] == ["--check-sv-stix-sets"]:
        check_sv_stix_sets(a[1])
    elif a[:1] == ["--check-sv-stix-reads"]:
        check_sv_stix_reads(a[1])
    elif a[:1] == ["--check-stix-truth"]:
        check_stix_truth(a[1])
    elif a[:1] == ["--check-cnv-stix-sets"]:
        check_cnv_stix_sets(a[1])
    elif a[:1] == ["--check-cnv"]:
        check_cnv(a[1])
    elif a[:1] == ["--check-tr"]:
        check_tr(a[1])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
