//! vep-check: what VEP says about a record and a transcript against what
//! nmd_projector says, for the three things both tools report in the same
//! form: the exons touched (VEP `EXON`, nmd_projector `exons_affected`),
//! the place in the protein (VEP `Protein_position`, nmd_projector
//! `protein_position`) and the kind of effect (VEP `Consequence`,
//! nmd_projector `frame` and `start_codon`). VEP must have been run with
//! `--numbers` and `--total_length`.
//!
//! A check only: no workflow step reads its output. One row per record and
//! transcript that both tools report (the transcript version is ignored),
//! and counts per notation and variant class.
//!
//! The VEP file is read as bytes, line by line: with `--use_transcript_ref`
//! VEP repeats the reference allele in every consequence entry, so one
//! line of a long deletion can hold gigabytes.
use crate::io::{create, open, put_str, write_counts, Res, Tsv};
use crate::text::Tally;
use clap::Args as ClapArgs;
use std::collections::HashMap;
use std::io::{BufRead, Write};

#[derive(ClapArgs)]
pub struct Args {
    /// VEP-annotated VCF with CSQ in INFO
    #[arg(long)]
    pub vep_vcf: String,
    /// nmd_projector table of the same records
    #[arg(long)]
    pub nmd_table: String,
    /// One row per record and transcript that both tools report
    #[arg(long)]
    pub out_table: String,
    #[arg(long)]
    pub counts: String,
}

struct Nmd {
    transcript: String,
    notation: String,
    class: String,
    exons: String,
    skipped: String,
    protein: String,
    frame: String,
    start: String,
    stop: String,
    decay: String,
    seen: bool,
}

fn base(id: &str) -> &str {
    id.split('.').next().unwrap_or(id)
}

/// `4/9` or `4-6/9` as (first, last, total); `?` gives None for that end.
fn span(text: &str) -> Option<(Option<u64>, Option<u64>, u64)> {
    let (range, total) = text.split_once('/')?;
    let total = total.parse().ok()?;
    let (a, b) = range.split_once('-').unwrap_or((range, range));
    Some((a.parse().ok(), b.parse().ok(), total))
}

pub fn exon_verdict(vep: &str, nmd: &str, skipped: &str) -> &'static str {
    match (span(vep), span(nmd)) {
        (None, None) => "both_none",
        (Some(_), None) => "vep_only",
        (None, Some(_)) => if skipped.is_empty() || skipped == "." { "nmd_only" } else { "nmd_only_exon_skipped_by_splice_site" },
        (Some(v), Some(n)) => {
            if v.2 != n.2 {
                return "different_exon_count";
            }
            let (Some(v1), Some(v2), Some(n1), Some(n2)) = (v.0, v.1, n.0, n.1) else { return "end_unknown" };
            if (v1, v2) == (n1, n2) {
                "same"
            } else if v1 <= n1 && v2 >= n2 {
                "vep_wider"
            } else if n1 <= v1 && n2 >= v2 {
                "nmd_wider"
            } else if v1 <= n2 && n1 <= v2 {
                "ranges_overlap"
            } else {
                "ranges_apart"
            }
        }
    }
}

pub fn protein_verdict(vep: &str, nmd: &str) -> &'static str {
    match (span(vep), span(nmd)) {
        (None, None) => "both_none",
        (Some(_), None) => "vep_only",
        (None, Some(_)) => "nmd_only",
        (Some(v), Some(n)) => {
            if v.2 != n.2 {
                return "different_protein_length";
            }
            let (Some(a), Some(b)) = (v.0, n.0) else { return "vep_start_unknown" };
            if a == b {
                "same_start"
            } else if a.abs_diff(b) <= 2 {
                "start_within_2"
            } else {
                "start_differs"
            }
        }
    }
}

pub fn vep_effect(consequence: &str) -> &'static str {
    let has = |t: &str| consequence.split('&').any(|c| c == t);
    if has("transcript_ablation") {
        "whole_transcript"
    } else if has("start_lost") {
        "start_lost"
    } else if has("frameshift_variant") {
        "frameshift"
    } else if has("stop_gained") {
        "new_stop"
    } else if has("stop_lost") {
        "stop_lost"
    } else if has("inframe_deletion") || has("inframe_insertion") || has("protein_altering_variant") {
        "in_frame"
    } else if has("splice_acceptor_variant") || has("splice_donor_variant") {
        "splice_site"
    } else if has("coding_sequence_variant") || has("feature_truncation") || has("feature_elongation") {
        "coding_unspecified"
    } else {
        "no_coding_change"
    }
}

pub fn nmd_effect(frame: &str, start: &str) -> &'static str {
    if matches!(start, "lost" | "lost_by_exon_skipping" | "changed") {
        return "start_lost";
    }
    match frame {
        "frameshift" => "frameshift",
        "in_frame_new_stop" => "new_stop",
        "in_frame_stop_lost" => "stop_lost",
        "in_frame" => "in_frame",
        "no_protein_change" => "no_coding_change",
        _ => "not_assessed",
    }
}

pub fn effect_verdict(vep: &str, nmd: &str) -> &'static str {
    if nmd == "not_assessed" {
        "nmd_not_assessed"
    } else if vep == nmd {
        "same"
    } else if matches!(vep, "whole_transcript" | "splice_site" | "coding_unspecified") {
        "vep_names_no_protein_effect"
    } else {
        "different"
    }
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

pub fn run(a: Args) -> Res<()> {
    let mut t = Tsv::open(&a.nmd_table)?;
    let cols: Vec<usize> = ["variant_id", "transcript_id", "notation", "variant_class", "exons_affected",
        "exons_skipped_splice_site", "protein_position", "frame", "start_codon", "stop_status", "decay"]
        .iter().map(|n| t.col(n)).collect::<Res<Vec<_>>>()?;
    let mut nmd: HashMap<String, Vec<Nmd>> = HashMap::new();
    let mut counts = Tally::default();
    while let Some(r) = t.row()? {
        let g = |i: usize| r[cols[i]].clone();
        nmd.entry(g(0)).or_default().push(Nmd { transcript: base(&r[cols[1]]).to_string(), notation: g(2), class: g(3),
            exons: g(4), skipped: g(5), protein: g(6), frame: g(7), start: g(8), stop: g(9), decay: g(10), seen: false });
        counts.add("nmd_rows", 1);
    }
    counts.add("nmd_records", nmd.len() as u64);

    let mut reader = open(&a.vep_vcf)?;
    let mut out = create(&a.out_table)?;
    put_str(&mut out, &["variant_id", "transcript_id", "notation", "variant_class", "vep_consequence", "vep_exon",
        "vep_intron", "vep_protein_position", "nmd_exons_affected", "nmd_protein_position", "nmd_frame",
        "nmd_start_codon", "nmd_stop_status", "nmd_decay", "exon_verdict", "protein_verdict", "vep_effect",
        "nmd_effect", "effect_verdict"])?;
    // places of the CSQ fields
    let (mut i_cons, mut i_type, mut i_feat, mut i_exon, mut i_intron, mut i_prot) = (None, None, None, None, None, None);
    let mut buf: Vec<u8> = Vec::new();
    loop {
        buf.clear();
        let n = reader.read_until(b'\n', &mut buf).map_err(|e| format!("{}: {}", a.vep_vcf, e))?;
        if n == 0 {
            break;
        }
        while buf.last().is_some_and(|c| *c == b'\n' || *c == b'\r') {
            buf.pop();
        }
        if buf.first() == Some(&b'#') {
            if buf.starts_with(b"##INFO=<ID=CSQ,") {
                let h = text(&buf);
                let format = h.split("Format: ").nth(1).ok_or("the CSQ header line names no Format")?;
                let format = format.trim_end_matches(&['"', '>'][..]);
                for (i, name) in format.split('|').enumerate() {
                    match name {
                        "Consequence" => i_cons = Some(i),
                        "Feature_type" => i_type = Some(i),
                        "Feature" => i_feat = Some(i),
                        "EXON" => i_exon = Some(i),
                        "INTRON" => i_intron = Some(i),
                        "Protein_position" => i_prot = Some(i),
                        _ => {}
                    }
                }
            }
            continue;
        }
        if buf.is_empty() {
            continue;
        }
        counts.add("vep_records", 1);
        // the first eight columns
        let mut tabs = [0usize; 8];
        let mut k = 0;
        for (i, c) in buf.iter().enumerate() {
            if *c == b'\t' {
                tabs[k] = i;
                k += 1;
                if k == 8 {
                    break;
                }
            }
        }
        if k < 7 {
            return Err(format!("{}: a record with fewer than 8 columns", a.vep_vcf));
        }
        let id = text(&buf[tabs[1] + 1..tabs[2]]);
        let Some(rows) = nmd.get_mut(&id) else { continue };
        counts.add("vep_records_with_nmd_rows", 1);
        let (Some(ic), Some(it), Some(ife), Some(ie), Some(ii), Some(ip)) = (i_cons, i_type, i_feat, i_exon, i_intron, i_prot)
            else { return Err(format!("{}: the CSQ header lacks Consequence, Feature_type, Feature, EXON, INTRON or \
                Protein_position (run VEP with --numbers and --total_length)", a.vep_vcf)) };
        let last = ic.max(it).max(ife).max(ie).max(ii).max(ip);
        let info_end = if k == 8 { tabs[7] } else { buf.len() };
        let info = &buf[tabs[6] + 1..info_end];
        // CSQ=... up to the next ';'
        let mut at = None;
        let mut p = 0;
        while p + 4 <= info.len() {
            if &info[p..p + 4] == b"CSQ=" && (p == 0 || info[p - 1] == b';') {
                at = Some(p + 4);
                break;
            }
            match info[p..].iter().position(|c| *c == b';') {
                Some(q) => p += q + 1,
                None => break,
            }
        }
        let Some(mut p) = at else {
            counts.add("vep_records_without_csq", 1);
            continue;
        };
        // entries are split on ','; fields on '|'; only the first fields are read
        let mut field: Vec<&[u8]> = Vec::with_capacity(last + 1);
        while p < info.len() && info[p] != b';' {
            field.clear();
            let mut start = p;
            let mut done = false;
            while p < info.len() {
                let c = info[p];
                if c == b'|' || c == b',' || c == b';' {
                    if field.len() <= last {
                        field.push(&info[start..p]);
                    }
                    start = p + 1;
                    if c != b'|' {
                        done = c == b';';
                        break;
                    }
                }
                p += 1;
            }
            if p >= info.len() && field.len() <= last {
                field.push(&info[start..]);
            }
            if field.len() > last && field[it] == b"Transcript" {
                let feature = text(field[ife]);
                let feature = base(&feature);
                if let Some(r) = rows.iter_mut().find(|r| r.transcript == feature && !r.seen) {
                    r.seen = true;
                    let (cons, exon, intron, prot) = (text(field[ic]), text(field[ie]), text(field[ii]), text(field[ip]));
                    let ev = exon_verdict(&exon, &r.exons, &r.skipped);
                    let pv = protein_verdict(&prot, &r.protein);
                    let (ve, ne) = (vep_effect(&cons), nmd_effect(&r.frame, &r.start));
                    let fv = effect_verdict(ve, ne);
                    put_str(&mut out, &[&id, &r.transcript, &r.notation, &r.class, &cons, &exon, &intron, &prot, &r.exons,
                        &r.protein, &r.frame, &r.start, &r.stop, &r.decay, ev, pv, ve, ne, fv])?;
                    let group = format!("{}\t{}", r.notation, r.class);
                    counts.add("pairs_in_both", 1);
                    counts.add(format!("exons\t{}\t{}", group, ev), 1);
                    counts.add(format!("protein_position\t{}\t{}", group, pv), 1);
                    counts.add(format!("effect\t{}\t{}", group, fv), 1);
                    counts.add(format!("effect_pair\t{}\tvep:{}\tnmd:{}", group, ve, ne), 1);
                    if intron.is_empty() == false && exon.is_empty() {
                        counts.add(format!("vep_intron_only\t{}\tnmd_exons:{}", group,
                            if r.exons.is_empty() || r.exons == "." { "none" } else { "some" }), 1);
                    }
                }
            }
            if done || p >= info.len() {
                break;
            }
            p += 1;
        }
    }
    for rows in nmd.values() {
        for r in rows {
            if !r.seen {
                counts.add(format!("pairs_only_in_nmd\t{}\t{}", r.notation, r.class), 1);
            }
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    write_counts(&a.counts, &counts.rows())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn verdicts() {
        assert_eq!(exon_verdict("4-6/9", "4-6/9", ""), "same");
        assert_eq!(exon_verdict("4/9", "4-6/9", ""), "nmd_wider");
        assert_eq!(exon_verdict("3-7/9", "4-6/9", ""), "vep_wider");
        assert_eq!(exon_verdict("3-5/9", "4-6/9", ""), "ranges_overlap");
        assert_eq!(exon_verdict("1/9", "4-6/9", ""), "ranges_apart");
        assert_eq!(exon_verdict("4/10", "4/9", ""), "different_exon_count");
        assert_eq!(exon_verdict("", "", ""), "both_none");
        assert_eq!(exon_verdict("", "5/9", "5"), "nmd_only_exon_skipped_by_splice_site");
        assert_eq!(exon_verdict("", "5/9", ""), "nmd_only");
        assert_eq!(exon_verdict("5/9", "", ""), "vep_only");
        assert_eq!(protein_verdict("27-30/403", "27/403"), "same_start");
        assert_eq!(protein_verdict("28/403", "27/403"), "start_within_2");
        assert_eq!(protein_verdict("90/403", "27/403"), "start_differs");
        assert_eq!(protein_verdict("27/400", "27/403"), "different_protein_length");
        assert_eq!(protein_verdict("?-30/403", "27/403"), "vep_start_unknown");
        assert_eq!(protein_verdict("", "27/403"), "nmd_only");
        assert_eq!(vep_effect("frameshift_variant&stop_gained"), "frameshift");
        assert_eq!(vep_effect("inframe_deletion&splice_region_variant"), "in_frame");
        assert_eq!(vep_effect("splice_donor_variant&coding_sequence_variant&intron_variant"), "splice_site");
        assert_eq!(vep_effect("intron_variant"), "no_coding_change");
        assert_eq!(nmd_effect("in_frame", "lost"), "start_lost");
        assert_eq!(nmd_effect("in_frame_new_stop", "kept"), "new_stop");
        assert_eq!(effect_verdict("frameshift", "frameshift"), "same");
        assert_eq!(effect_verdict("coding_unspecified", "frameshift"), "vep_names_no_protein_effect");
        assert_eq!(effect_verdict("in_frame", "frameshift"), "different");
        assert_eq!(effect_verdict("in_frame", "not_assessed"), "nmd_not_assessed");
    }

    #[test]
    fn reads_csq_entries() {
        let dir = std::env::temp_dir().join(format!("privasv_vep_check_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let f = |n: &str| dir.join(n).to_string_lossy().into_owned();
        fs::write(f("nmd.tsv"), "variant_id\ttranscript_id\tnotation\tvariant_class\texons_affected\t\
            exons_skipped_splice_site\tprotein_position\tframe\tstart_codon\tstop_status\tdecay\n\
            R1\tENST1.4\twritten_out\tdeletion\t4/9\t\t27/403\tframeshift\tkept\tnew\texpected\n\
            R1\tENST9.1\twritten_out\tdeletion\t\t\t\tno_protein_change\tkept\tnormal\tnot_expected\n\
            R2\tENST2.1\twritten_out\tinsertion\t2/5\t\t10-11/90\tin_frame\tkept\tnormal\tnot_expected\n\
            R3\tENST3.1\tsymbolic\tdeletion\t1-3/3\t\t1/50\tframeshift\tlost\tnone\tnot_assessed\n").unwrap();
        fs::write(f("vep.vcf"), "##fileformat=VCFv4.2\n\
            ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: \
            Allele|Consequence|IMPACT|Feature_type|Feature|EXON|INTRON|Protein_position|GIVEN_REF\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
            chr1\t100\tR1\tACGT\tA\t.\tPASS\tSVTYPE=DEL;CSQ=-|frameshift_variant|HIGH|Transcript|ENST1.5|4/9||27-28/403|ACGT,\
            -|intron_variant|MODIFIER|Transcript|ENST9.1||2/7||ACGT,-|regulatory_region_variant|MODIFIER|RegulatoryFeature|ENSR1||||ACGT;END=103\tGT\t0/1\n\
            chr1\t200\tR2\tA\tACCC\t.\tPASS\tCSQ=CCC|inframe_insertion|MODERATE|Transcript|ENST2.1|3/5||10-11/90|A\tGT\t0/1\n\
            chr1\t300\tR3\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=900\tGT\t0/1\n\
            chr1\t400\tR4\tA\tC\t.\tPASS\tCSQ=C|missense_variant|MODERATE|Transcript|ENST4.1|1/1||5/9|A\tGT\t0/1\n").unwrap();
        run(Args { vep_vcf: f("vep.vcf"), nmd_table: f("nmd.tsv"), out_table: f("pairs.tsv"), counts: f("counts.tsv") }).unwrap();
        let pairs = fs::read_to_string(f("pairs.tsv")).unwrap();
        let row = |id: &str, tr: &str| pairs.lines().find(|l| l.starts_with(&format!("{}\t{}\t", id, tr))).unwrap().to_string();
        assert!(row("R1", "ENST1").ends_with("same\tsame_start\tframeshift\tframeshift\tsame"), "{}", row("R1", "ENST1"));
        assert!(row("R1", "ENST9").ends_with("both_none\tboth_none\tno_coding_change\tno_coding_change\tsame"));
        assert!(row("R2", "ENST2").ends_with("different_exon_count\tsame_start\tin_frame\tin_frame\tsame") == false);
        assert!(row("R2", "ENST2").ends_with("ranges_apart\tsame_start\tin_frame\tin_frame\tsame"), "{}", row("R2", "ENST2"));
        assert_eq!(pairs.lines().count(), 4);
        let counts = fs::read_to_string(f("counts.tsv")).unwrap();
        for line in ["nmd_rows\t4", "vep_records\t4", "vep_records_with_nmd_rows\t3", "vep_records_without_csq\t1",
            "pairs_in_both\t3", "pairs_only_in_nmd\tsymbolic\tdeletion\t1",
            "vep_intron_only\twritten_out\tdeletion\tnmd_exons:none\t1"] {
            assert!(counts.lines().any(|l| l == line), "{} not in\n{}", line, counts);
        }
        fs::remove_dir_all(&dir).unwrap();
    }
}
