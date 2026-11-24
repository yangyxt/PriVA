//! The MANE Select transcripts of an Ensembl annotation, and optionally its
//! protein-coding transcripts, one ID with version per line, sorted.
//!
//! Nirvana 3.25.1 marks MANE Select only on RefSeq transcript entries, so the
//! Nirvana reader takes the Ensembl MANE Select transcripts from the
//! annotation (GTF or GFF3 transcript lines with the tag MANE_Select).
//! --protein-coding-out writes the transcripts the annotation types
//! protein_coding (GTF transcript_biotype or transcript_type, GFF3 biotype);
//! Nirvana's own type 'mRNA' is wider (counted on the TruPath cohort, 20
//! November 2026), so the reader counts a record's protein-coding
//! transcripts with this list, and Filter A reads that count.
use crate::gtf::{after_colon, gff, quoted, transcript_line};
use crate::io::{create, open, Res};
use crate::text::fields;
use clap::Args as ClapArgs;
use std::collections::BTreeSet;
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct Args {
    /// GTF or GFF3, plain or .gz
    #[arg(long)]
    pub annotation: String,
    /// MANE Select transcripts
    #[arg(long)]
    pub out: String,
    /// Transcripts typed protein_coding
    #[arg(long)]
    pub protein_coding_out: Option<String>,
}

fn mane_select(attributes: &str) -> bool {
    attributes.split(';').any(|s| {
        s.find("tag ").into_iter().chain(s.find("tag=")).min().is_some_and(|i| s[i + 4..].contains("MANE_Select"))
    })
}

fn protein_coding(attributes: &str) -> bool {
    ["transcript_biotype", "transcript_type"].iter().any(|k| attributes.contains(&format!("{} \"protein_coding\"", k)))
        || attributes.split(';').any(|s| s == "biotype=protein_coding")
}

/// The transcript ID with version, from GTF or GFF3 attributes.
fn transcript_id(a: &str) -> Option<String> {
    let (id, version) = match quoted(a, "transcript_id") {
        Some(id) => (id, quoted(a, "transcript_version")),
        None => (after_colon(gff(a, "ID")?), gff(a, "version")),
    };
    Some(match version {
        Some(v) if !id.contains('.') => format!("{}.{}", id, v),
        _ => id.to_string(),
    })
}

fn write(path: &str, ids: &BTreeSet<String>) -> Res<()> {
    let mut w = create(path)?;
    for id in ids {
        writeln!(w, "{}", id).map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

pub fn run(a: Args) -> Res<()> {
    let (mut mane, mut coding) = (BTreeSet::new(), BTreeSet::new());
    for line in open(&a.annotation)?.lines() {
        let line = line.map_err(|e| format!("{}: {}", a.annotation, e))?;
        if line.starts_with('#') {
            continue;
        }
        let f = fields(&line);
        let Some(attributes) = transcript_line(&f) else { continue };
        let (m, c) = (mane_select(attributes), protein_coding(attributes));
        if !m && !c {
            continue;
        }
        let Some(id) = transcript_id(attributes) else { continue };
        if m {
            mane.insert(id.clone());
        }
        if c {
            coding.insert(id);
        }
    }
    if mane.is_empty() {
        return Err("no transcript with the tag MANE_Select found".into());
    }
    write(&a.out, &mane)?;
    eprintln!("MANE Select transcripts: {}", mane.len());
    if let Some(path) = &a.protein_coding_out {
        if coding.is_empty() {
            return Err("no transcript typed protein_coding found".into());
        }
        write(path, &coding)?;
        eprintln!("protein-coding transcripts: {}", coding.len());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gtf_and_gff3_attributes() {
        let gtf = "gene_id \"G\"; transcript_id \"ENST1\"; transcript_version \"3\"; \
            transcript_biotype \"protein_coding\"; tag \"basic\"; tag \"MANE_Select\";";
        assert!(mane_select(gtf) && protein_coding(gtf));
        assert_eq!(transcript_id(gtf).unwrap(), "ENST1.3");
        let gff3 = "ID=transcript:ENST2;Parent=gene:G;biotype=protein_coding;tag=basic,MANE_Select;version=4";
        assert!(mane_select(gff3) && protein_coding(gff3));
        assert_eq!(transcript_id(gff3).unwrap(), "ENST2.4");
        let other = "transcript_id \"ENST3.1\"; transcript_version \"1\"; tag \"MANE_Plus_Clinical\"; \
            transcript_biotype \"nonsense_mediated_decay\";";
        assert!(!mane_select(other) && !protein_coding(other));
        assert_eq!(transcript_id(other).unwrap(), "ENST3.1");
    }
}
