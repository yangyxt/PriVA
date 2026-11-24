//! Filter A: keep the records that touch at least one protein-coding
//! transcript, or that have a pathogenic history entry. Upstream and
//! downstream do not count. Breakends count when either end touches one.
//!
//! Two sources for "touches a protein-coding transcript":
//!   --nirvana-records  Nirvana's own overlap (user, 20 November 2026:
//!                      "Yes, Nirvana first"): the Nirvana reader's
//!                      record table, column protein_coding_transcripts
//!                      (transcripts the annotation types protein_coding
//!                      whose consequence is not only upstream or
//!                      downstream). The other end of a breakend is the
//!                      record named by INFO/MATEID; without one, the
//!                      record at the position its ALT gives; without
//!                      either, the breakend is judged on its own end.
//!   --nirvana-transcripts  the same overlap, read from the Nirvana JSON
//!                      itself (user, 23 November 2026: "the nextflow task
//!                      use the tool to read the protein overlapping
//!                      information from JSON ... And then decide the
//!                      filter on those annotations"): the table of
//!                        variant_judge nirvana-query
//!                          --per variants.transcripts --keep-empty
//!                          --fields variant_id=id,transcript=.transcript,
//!                                   source=.source,consequence=.consequence
//!                      (or '-' to read it from that command directly).
//!                      A transcript counts when its source is --source,
//!                      its ID is in --protein-coding-ids and its
//!                      consequence terms are not all in
//!                      --outside-consequences. Nirvana's own type 'mRNA'
//!                      is not used: it also covers Ensembl's decay-prone
//!                      transcripts. The other end of a breakend is found
//!                      as above, its place taken from the VCF.
//!   --gtf              the span (exons and introns, start to end) of a
//!                      transcript with transcript_biotype protein_coding;
//!                      used for CNV records, which Nirvana did not
//!                      annotate.
use crate::gtf::bare;
use crate::io::{create, field, put, put_str, read_ids, read_lines, write_counts, Res, Tsv};
use crate::vcf::{mate, Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::HashMap;
use std::io::Write;

/// The --fields of the nirvana-query call (--per variants.transcripts
/// --keep-empty) that writes --nirvana-transcripts: column=path in the
/// Nirvana JSON.
pub const TRANSCRIPT_FIELDS: &str = "variant_id=id,transcript=.transcript,source=.source,consequence=.consequence";

#[derive(ClapArgs)]
pub struct Args {
    /// Cohort VCF (genotypes are not read)
    #[arg(long)]
    pub vcf: String,
    /// GTF (Ensembl): transcripts with transcript_biotype protein_coding
    #[arg(long, required_unless_present_any = ["nirvana_records", "nirvana_transcripts"],
        conflicts_with_all = ["nirvana_records", "nirvana_transcripts"])]
    pub gtf: Option<String>,
    /// Nirvana reader's record table of this VCF (column
    /// protein_coding_transcripts): Nirvana's overlap instead of the GTF
    #[arg(long)]
    pub nirvana_records: Option<String>,
    /// Table of nirvana-query with the columns variant_id, transcript,
    /// source and consequence, one row per record and transcript ('-':
    /// standard input): Nirvana's overlap, decided here
    #[arg(long, conflicts_with = "nirvana_records", requires = "protein_coding_ids")]
    pub nirvana_transcripts: Option<String>,
    /// Transcript IDs the annotation types protein_coding, one per line
    #[arg(long)]
    pub protein_coding_ids: Option<String>,
    /// Transcript source that counts (with --nirvana-transcripts)
    #[arg(long, default_value = "Ensembl")]
    pub source: String,
    /// A transcript whose consequence terms are all in this list lies
    /// beside the record and does not count; 'none' counts every one
    #[arg(long, default_value = "upstream_gene_variant,downstream_gene_variant")]
    pub outside_consequences: String,
    /// Record IDs with a pathogenic history entry (kept as well)
    #[arg(long)]
    pub history_ids: Option<String>,
    #[arg(long)]
    pub out_ids: String,
    #[arg(long)]
    pub out_table: String,
    #[arg(long)]
    pub counts: String,
}

pub fn norm_chrom(c: &str) -> String {
    let c = c.strip_prefix("chr").unwrap_or(c);
    match c {
        "M" | "MT" => "MT".to_string(),
        _ => c.to_string(),
    }
}

/// Gene spans (union of each gene's protein-coding transcripts), per
/// chromosome sorted by start, with the running maximum end.
pub struct Spans {
    by_chrom: HashMap<String, (Vec<(u64, u64)>, Vec<u64>)>,
    pub genes: usize,
}

impl Spans {
    pub fn load(gtf: &str) -> Res<Spans> {
        let mut genes: HashMap<(String, String), (u64, u64)> = HashMap::new();
        for line in read_lines(gtf)? {
            if line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.splitn(9, '\t').collect();
            if f.len() < 9 || f[2] != "transcript" {
                continue;
            }
            let attrs = f[8];
            let coding = attrs.contains("transcript_biotype \"protein_coding\"")
                || attrs.contains("transcript_type \"protein_coding\"");
            if !coding {
                continue;
            }
            let gene = attrs
                .split(';')
                .map(|s| s.trim())
                .find(|s| s.starts_with("gene_id "))
                .map(|s| s.trim_start_matches("gene_id ").trim_matches('"').to_string())
                .unwrap_or_default();
            let (s, e): (u64, u64) = match (f[3].parse(), f[4].parse()) {
                (Ok(s), Ok(e)) => (s, e),
                _ => continue,
            };
            let entry = genes.entry((norm_chrom(f[0]), gene)).or_insert((s, e));
            entry.0 = entry.0.min(s);
            entry.1 = entry.1.max(e);
        }
        let n = genes.len();
        let mut by: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
        for ((c, _), span) in genes {
            by.entry(c).or_default().push(span);
        }
        let mut by_chrom = HashMap::new();
        for (c, mut v) in by {
            v.sort();
            let mut run = Vec::with_capacity(v.len());
            let mut m = 0;
            for x in &v {
                m = m.max(x.1);
                run.push(m);
            }
            by_chrom.insert(c, (v, run));
        }
        if n == 0 {
            return Err(format!("{}: no protein_coding transcript found", gtf));
        }
        Ok(Spans { by_chrom, genes: n })
    }

    /// Number of protein-coding gene spans overlapping [s, e].
    pub fn count(&self, chrom: &str, s: u64, e: u64) -> usize {
        let Some((v, run)) = self.by_chrom.get(&norm_chrom(chrom)) else { return 0 };
        let hi = v.partition_point(|x| x.0 <= e);
        let mut n = 0;
        let mut i = hi;
        while i > 0 {
            i -= 1;
            if run[i] < s {
                break;
            }
            if v[i].1 >= s {
                n += 1;
            }
        }
        n
    }
}

/// The reference stretches a record touches: its span, an insertion
/// point, or both ends of a breakend.
pub fn record_spans(r: &Rec) -> Vec<(String, u64, u64)> {
    let pos = r.pos();
    let t = r.sv_type();
    if t == "BND" {
        let mut v = vec![(r.chrom().to_string(), pos, pos)];
        if let Some((c, p)) = mate(r.alt()) {
            v.push((c, p, p));
        }
        return v;
    }
    if t == "INS" {
        return vec![(r.chrom().to_string(), pos, pos + 1)];
    }
    vec![(r.chrom().to_string(), pos, r.end())]
}

pub fn run(a: Args) -> Res<()> {
    if let Some(p) = a.nirvana_records.clone() {
        let nirvana = NirvanaOverlap::load(&p)?;
        return run_nirvana(&a, nirvana, &p);
    }
    if let Some(p) = a.nirvana_transcripts.clone() {
        let mut nirvana = NirvanaOverlap::from_transcripts(&p, a.protein_coding_ids.as_deref().unwrap_or_default(),
            &a.source, &a.outside_consequences)?;
        nirvana.ends_from(&a.vcf)?;
        return run_nirvana(&a, nirvana, &p);
    }
    let spans = Spans::load(a.gtf.as_deref().unwrap_or_default())?;
    let history = match &a.history_ids {
        Some(p) => read_ids(p)?,
        None => Default::default(),
    };
    let mut vcf = Vcf::open(&a.vcf)?;
    let mut ids = create(&a.out_ids)?;
    let mut table = create(&a.out_table)?;
    put_str(&mut table, &["variant_id", "sv_type", "chrom", "start", "end", "protein_coding_genes", "pathogenic_history", "filter_a"])?;
    let (mut read, mut coding, mut hist_only, mut dropped) = (0u64, 0u64, 0u64, 0u64);
    let mut by_type: HashMap<String, (u64, u64)> = HashMap::new();
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        read += 1;
        let id = r.id();
        let t = r.sv_type();
        let genes: usize = record_spans(&r).iter().map(|(c, s, e)| spans.count(c, *s, *e)).sum();
        let hist = history.contains(&id);
        let verdict = if genes > 0 {
            coding += 1;
            "kept_coding_overlap"
        } else if hist {
            hist_only += 1;
            "kept_pathogenic_history"
        } else {
            dropped += 1;
            "dropped_no_coding_overlap"
        };
        let e = by_type.entry(t.clone()).or_default();
        e.0 += 1;
        if genes > 0 || hist {
            e.1 += 1;
            writeln!(ids, "{}", id).map_err(|e| e.to_string())?;
        }
        put(&mut table, &[id, t, r.chrom().to_string(), r.pos().to_string(), r.end().to_string(),
            genes.to_string(), if hist { "yes".into() } else { "no".into() }, verdict.into()])?;
    }
    ids.flush().map_err(|e| e.to_string())?;
    table.flush().map_err(|e| e.to_string())?;
    let mut counts = vec![
        ("records_read".to_string(), read.to_string()),
        ("overlap_source".to_string(), "annotation_file".to_string()),
        ("protein_coding_gene_spans".to_string(), spans.genes.to_string()),
        ("kept_coding_overlap".to_string(), coding.to_string()),
        ("kept_pathogenic_history_only".to_string(), hist_only.to_string()),
        ("dropped".to_string(), dropped.to_string()),
    ];
    let mut types: Vec<_> = by_type.into_iter().collect();
    types.sort();
    for (t, (n, k)) in types {
        counts.push((format!("read:{}", t), n.to_string()));
        counts.push((format!("kept:{}", t), k.to_string()));
    }
    write_counts(&a.counts, &counts)
}

/// The Nirvana reader's record table: protein-coding transcripts each
/// record touches, and for breakend ends their position.
pub struct NirvanaOverlap {
    by_id: HashMap<String, u64>,
    by_end: HashMap<(String, u64), bool>,
}

impl NirvanaOverlap {
    pub fn load(path: &str) -> Res<NirvanaOverlap> {
        let mut t = Tsv::open(path)?;
        let (vi, ci, pi) = (t.col("variant_id")?, t.col("chrom")?, t.col("pos")?);
        let ni = t.col("protein_coding_transcripts").map_err(|e| {
            format!("{}; run the Nirvana reader with --protein-coding-ids", e)
        })?;
        let mi = t.opt_col("mate_chrom");
        let mut by_id = HashMap::new();
        let mut by_end: HashMap<(String, u64), bool> = HashMap::new();
        let (mut unassessed, mut repeated) = (0u64, 0u64);
        while let Some(row) = t.row()? {
            let n = match field(&row, ni).parse::<u64>() {
                Ok(n) => n,
                Err(_) => {
                    unassessed += 1;
                    continue;
                }
            };
            if by_id.insert(field(&row, vi).to_string(), n).is_some() {
                repeated += 1;
            }
            let breakend = mi.map_or(false, |m| field(&row, m) != ".");
            if breakend {
                if let Ok(p) = field(&row, pi).parse::<u64>() {
                    *by_end.entry((norm_chrom(field(&row, ci)), p)).or_insert(false) |= n > 0;
                }
            }
        }
        if unassessed > 0 {
            return Err(format!("{}: {} records have no protein_coding_transcripts value; \
                run the Nirvana reader with --protein-coding-ids", path, unassessed));
        }
        if repeated > 0 {
            return Err(format!("{}: {} variant IDs occur more than once", path, repeated));
        }
        Ok(NirvanaOverlap { by_id, by_end })
    }

    /// The same counts from the JSON's own transcript entries: the table
    /// of nirvana-query, one row per record and transcript.
    pub fn from_transcripts(path: &str, coding_ids: &str, source: &str, outside: &str) -> Res<NirvanaOverlap> {
        let coding: std::collections::HashSet<String> = read_lines(coding_ids)?.iter().map(|l| l.trim())
            .filter(|l| !l.is_empty()).map(|l| bare(l).to_string()).collect();
        if coding.is_empty() {
            return Err(format!("{} lists no transcript", coding_ids));
        }
        let outside: std::collections::HashSet<&str> =
            if outside == "none" { Default::default() } else { outside.split(',').collect() };
        let mut t = Tsv::open(path)?;
        let (vi, ti, si, ci) = (t.col("variant_id")?, t.col("transcript")?, t.col("source")?, t.col("consequence")?);
        let mut by_id: HashMap<String, u64> = HashMap::new();
        while let Some(row) = t.row()? {
            let n = by_id.entry(field(&row, vi).to_string()).or_insert(0);
            if field(&row, si) != source || !coding.contains(bare(field(&row, ti))) {
                continue;
            }
            // one term, or a JSON list of terms; '.' when there is none
            let text = field(&row, ci);
            let terms: Vec<String> = if text.starts_with('[') {
                serde_json::from_str(text).map_err(|e| format!("{}: consequence '{}': {}", path, text, e))?
            } else if text == "." { Vec::new() } else { vec![text.to_string()] };
            let beside = !outside.is_empty() && !terms.is_empty() && terms.iter().all(|x| outside.contains(x.as_str()));
            if !beside {
                *n += 1;
            }
        }
        Ok(NirvanaOverlap { by_id, by_end: HashMap::new() })
    }

    /// Where the breakend records lie, from the VCF, for finding a
    /// breakend's other end by its position.
    pub fn ends_from(&mut self, vcf: &str) -> Res<()> {
        let mut v = Vcf::open(vcf)?;
        while let Some(line) = v.next_line()? {
            let r = Rec::parse(&line)?;
            if mate(r.alt()).is_some() {
                if let Some(n) = self.by_id.get(&r.id()) {
                    *self.by_end.entry((norm_chrom(r.chrom()), r.pos())).or_insert(false) |= *n > 0;
                }
            }
        }
        Ok(())
    }

    pub fn own(&self, id: &str) -> Option<u64> {
        self.by_id.get(id).copied()
    }

    /// Whether the other end of a breakend touches a protein-coding
    /// transcript, and how that end was found: by INFO/MATEID, by the
    /// position in ALT, or not at all (None).
    pub fn other_end(&self, r: &Rec) -> (Option<bool>, &'static str) {
        if let Some(m) = r.info("MATEID") {
            if let Some(n) = m.split(',').next().and_then(|id| self.by_id.get(id)) {
                return (Some(*n > 0), "by_mate_id");
            }
        }
        if let Some((c, p)) = mate(r.alt()) {
            if let Some(hit) = self.by_end.get(&(norm_chrom(&c), p)) {
                return (Some(*hit), "by_position");
            }
        }
        (None, "not_a_record")
    }
}

/// Filter A's verdict from the protein-coding transcripts the record
/// touches, its other end (breakends only) and pathogenic history.
pub fn nirvana_verdict(own: u64, other: Option<bool>, history: bool) -> &'static str {
    if own > 0 {
        "kept_coding_overlap"
    } else if other == Some(true) {
        "kept_other_end_overlap"
    } else if history {
        "kept_pathogenic_history"
    } else {
        "dropped_no_coding_overlap"
    }
}

fn run_nirvana(a: &Args, nirvana: NirvanaOverlap, path: &str) -> Res<()> {
    let history = match &a.history_ids {
        Some(p) => read_ids(p)?,
        None => Default::default(),
    };
    let mut vcf = Vcf::open(&a.vcf)?;
    let mut ids = create(&a.out_ids)?;
    let mut table = create(&a.out_table)?;
    put_str(&mut table, &["variant_id", "sv_type", "chrom", "start", "end", "protein_coding_transcripts",
        "other_end_touches_protein_coding", "pathogenic_history", "filter_a"])?;
    let mut tally: HashMap<String, u64> = HashMap::new();
    let mut by_type: HashMap<String, (u64, u64)> = HashMap::new();
    let (mut read, mut missing) = (0u64, 0u64);
    while let Some(line) = vcf.next_line()? {
        let r = Rec::parse(&line)?;
        read += 1;
        let id = r.id();
        let t = r.sv_type();
        let Some(own) = nirvana.own(&id) else {
            missing += 1;
            continue;
        };
        let (other, how) = if t == "BND" { nirvana.other_end(&r) } else { (None, "") };
        if t == "BND" {
            *tally.entry(format!("breakend_other_end_{}", how)).or_default() += 1;
        }
        let hist = history.contains(&id);
        let verdict = nirvana_verdict(own, other, hist);
        *tally.entry(verdict.to_string()).or_default() += 1;
        let e = by_type.entry(t.clone()).or_default();
        e.0 += 1;
        if verdict.starts_with("kept") {
            e.1 += 1;
            writeln!(ids, "{}", id).map_err(|e| e.to_string())?;
        }
        let other_text = match other {
            Some(true) => "yes",
            Some(false) => "no",
            None if t == "BND" => "not_a_record",
            None => ".",
        };
        put(&mut table, &[id, t, r.chrom().to_string(), r.pos().to_string(), r.end().to_string(),
            own.to_string(), other_text.into(), if hist { "yes".into() } else { "no".into() }, verdict.into()])?;
    }
    if missing > 0 {
        return Err(format!("{} of {} records of {} are not in Nirvana's table {}; \
            the Nirvana JSON must be the annotation of this VCF", missing, read, a.vcf, path));
    }
    ids.flush().map_err(|e| e.to_string())?;
    table.flush().map_err(|e| e.to_string())?;
    let get = |k: &str| tally.get(k).copied().unwrap_or(0).to_string();
    let mut counts = vec![
        ("records_read".to_string(), read.to_string()),
        ("overlap_source".to_string(), "nirvana".to_string()),
        ("kept_coding_overlap".to_string(), get("kept_coding_overlap")),
        ("kept_other_end_overlap".to_string(), get("kept_other_end_overlap")),
        ("kept_pathogenic_history_only".to_string(), get("kept_pathogenic_history")),
        ("dropped".to_string(), get("dropped_no_coding_overlap")),
    ];
    let mut ways: Vec<_> = tally.iter().filter(|(k, _)| k.starts_with("breakend_other_end_")).collect();
    ways.sort();
    for (k, n) in ways {
        counts.push((k.clone(), n.to_string()));
    }
    let mut types: Vec<_> = by_type.into_iter().collect();
    types.sort();
    for (t, (n, k)) in types {
        counts.push((format!("read:{}", t), n.to_string()));
        counts.push((format!("kept:{}", t), k.to_string()));
    }
    write_counts(&a.counts, &counts)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(rows: &[&str]) -> NirvanaOverlap {
        let path = std::env::temp_dir().join(format!("variant_judge_nirvana_{}_{}.tsv",
            std::process::id(), rows.len()));
        let mut text = String::from("variant_id\tchrom\tpos\tend\tmate_chrom\tmate_pos\tprotein_coding_transcripts\n");
        for r in rows {
            text.push_str(r);
            text.push('\n');
        }
        std::fs::write(&path, text).unwrap();
        let t = NirvanaOverlap::load(path.to_str().unwrap()).unwrap();
        std::fs::remove_file(&path).ok();
        t
    }

    #[test]
    fn verdict_order() {
        assert_eq!(nirvana_verdict(2, None, false), "kept_coding_overlap");
        assert_eq!(nirvana_verdict(0, Some(true), false), "kept_other_end_overlap");
        assert_eq!(nirvana_verdict(0, Some(false), true), "kept_pathogenic_history");
        assert_eq!(nirvana_verdict(0, None, false), "dropped_no_coding_overlap");
    }

    #[test]
    fn other_end_by_mate_id_then_position() {
        let t = table(&[
            "B1\tchr1\t100\t100\tchrX\t510\t0",
            "B2\tchrX\t500\t500\tchr1\t100\t3",
            "B3\tchr2\t700\t700\tchr2\t900\t0",
            "B4\tchr2\t900\t900\tchr2\t700\t1",
        ]);
        // MATEID names B2, whose position (500) differs from the ALT (510)
        let r1 = Rec::parse("chr1\t100\tB1\tN\tN[chrX:510[\t.\tPASS\tSVTYPE=BND;MATEID=B2").unwrap();
        assert_eq!(t.other_end(&r1), (Some(true), "by_mate_id"));
        // no MATEID: the record at the ALT's position (B4 at chr2:900)
        let r3 = Rec::parse("2\t700\tB3\tN\tN[chr2:900[\t.\tPASS\tSVTYPE=BND").unwrap();
        assert_eq!(t.other_end(&r3), (Some(true), "by_position"));
        // neither: judged on its own end
        let r5 = Rec::parse("chr3\t10\tB5\tN\tN[chr3:20[\t.\tPASS\tSVTYPE=BND;MATEID=B9").unwrap();
        assert_eq!(t.other_end(&r5), (None, "not_a_record"));
        assert_eq!(t.own("B2"), Some(3));
        assert_eq!(t.own("B9"), None);
    }

    #[test]
    fn a_record_missing_from_the_table_stops_the_run() {
        let dir = std::env::temp_dir().join(format!("variant_judge_missing_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        std::fs::write(f("in.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
            chr1\t10\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=50\n\
            chr1\t90\tA2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=99\n").unwrap();
        std::fs::write(f("records.tsv"), "variant_id\tchrom\tpos\tprotein_coding_transcripts\nA1\tchr1\t10\t1\n").unwrap();
        let a = Args { vcf: f("in.vcf"), gtf: None, nirvana_records: Some(f("records.tsv")), nirvana_transcripts: None,
            protein_coding_ids: None, source: "Ensembl".into(), outside_consequences: "none".into(), history_ids: None,
            out_ids: f("ids.txt"), out_table: f("table.tsv"), counts: f("counts.tsv") };
        let e = run(a).err().unwrap();
        std::fs::remove_dir_all(&dir).ok();
        assert!(e.contains("1 of 2 records"), "{}", e);
    }

    #[test]
    fn overlap_decided_from_the_transcript_rows() {
        let dir = std::env::temp_dir().join(format!("variant_judge_transcripts_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_str().unwrap().to_string();
        std::fs::write(f("coding.txt"), "ENST1.4\nENST2\n").unwrap();
        // A1: one counted, one beside, one of another source, one not in the
        // list; A2: no transcript at all; B1 and B2: a junction's two ends
        std::fs::write(f("rows.tsv"), "variant_id\ttranscript\tsource\tconsequence\n\
            A1\tENST1.9\tEnsembl\t[\"intron_variant\",\"upstream_gene_variant\"]\n\
            A1\tENST2.1\tEnsembl\tdownstream_gene_variant\n\
            A1\tENST1.9\tRefSeq\tintron_variant\n\
            A1\tENST7.1\tEnsembl\tintron_variant\n\
            A2\t.\t.\t.\n\
            B1\t.\t.\t.\n\
            B2\tENST2.3\tEnsembl\t.\n").unwrap();
        std::fs::write(f("in.vcf"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
            chr1\t10\tA1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=50\n\
            chr1\t90\tA2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=99\n\
            chr2\t700\tB1\tN\tN[chr2:900[\t.\tPASS\tSVTYPE=BND\n\
            chr2\t900\tB2\tN\t]chr2:700]N\t.\tPASS\tSVTYPE=BND\n").unwrap();
        let a = Args { vcf: f("in.vcf"), gtf: None, nirvana_records: None, nirvana_transcripts: Some(f("rows.tsv")),
            protein_coding_ids: Some(f("coding.txt")), source: "Ensembl".into(),
            outside_consequences: "upstream_gene_variant,downstream_gene_variant".into(), history_ids: None,
            out_ids: f("ids.txt"), out_table: f("table.tsv"), counts: f("counts.tsv") };
        run(a).unwrap();
        let ids = std::fs::read_to_string(f("ids.txt")).unwrap();
        let table = std::fs::read_to_string(f("table.tsv")).unwrap();
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(ids, "A1\nB1\nB2\n");
        assert!(table.contains("A1\tDEL\tchr1\t10\t50\t1\t.\tno\tkept_coding_overlap"), "{}", table);
        assert!(table.contains("A2\tDEL\tchr1\t90\t99\t0\t.\tno\tdropped_no_coding_overlap"), "{}", table);
        assert!(table.contains("\t0\tyes\tno\tkept_other_end_overlap"), "{}", table);
    }

    #[test]
    fn unassessed_records_are_an_error() {
        let path = std::env::temp_dir().join(format!("variant_judge_nirvana_dot_{}.tsv", std::process::id()));
        std::fs::write(&path, "variant_id\tchrom\tpos\tprotein_coding_transcripts\nS1\tchr1\t5\t.\n").unwrap();
        let e = NirvanaOverlap::load(path.to_str().unwrap()).err().unwrap();
        std::fs::remove_file(&path).ok();
        assert!(e.contains("--protein-coding-ids"), "{}", e);
    }
}
