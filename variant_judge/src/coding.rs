//! Step 2, Filter A: keep the records that overlap the span (exons and
//! introns, start to end) of at least one protein-coding transcript, or
//! that have a pathogenic history entry. Upstream and downstream do not
//! count. Breakends count when either end lies inside such a span.
use crate::io::{create, put, put_str, read_ids, read_lines, write_counts, Res};
use crate::vcf::{mate, Rec, Vcf};
use clap::Args as ClapArgs;
use std::collections::HashMap;
use std::io::Write;

#[derive(ClapArgs)]
pub struct Args {
    /// Cohort VCF (genotypes are not read)
    #[arg(long)]
    pub vcf: String,
    /// GTF (Ensembl): transcripts with transcript_biotype protein_coding
    #[arg(long)]
    pub gtf: String,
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
    let spans = Spans::load(&a.gtf)?;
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
