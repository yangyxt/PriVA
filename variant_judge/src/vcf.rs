//! Minimal VCF reading: header lines, sample names, record fields.
use crate::io::{open, Res};
use std::io::BufRead;

pub struct Vcf {
    reader: Box<dyn BufRead>,
    pub header: Vec<String>,
    pub samples: Vec<String>,
    path: String,
    buf: String,
}

impl Vcf {
    pub fn open(path: &str) -> Res<Vcf> {
        let mut reader = open(path)?;
        let mut header = Vec::new();
        let samples;
        let mut line = String::new();
        loop {
            line.clear();
            let n = reader.read_line(&mut line).map_err(|e| format!("{}: {}", path, e))?;
            if n == 0 {
                return Err(format!("{} has no #CHROM line", path));
            }
            let l = line.trim_end_matches(&['\n', '\r'][..]);
            if l.starts_with("##") {
                header.push(l.to_string());
            } else if l.starts_with("#CHROM") {
                samples = l.split('\t').skip(9).map(String::from).collect();
                header.push(l.to_string());
                break;
            } else {
                return Err(format!("{}: header expected before records", path));
            }
        }
        Ok(Vcf { reader, header, samples, path: path.to_string(), buf: String::new() })
    }

    /// The next record line (newline removed), or None at the end.
    pub fn next_line(&mut self) -> Res<Option<String>> {
        loop {
            self.buf.clear();
            let n = self.reader.read_line(&mut self.buf).map_err(|e| format!("{}: {}", self.path, e))?;
            if n == 0 {
                return Ok(None);
            }
            let l = self.buf.trim_end_matches(&['\n', '\r'][..]);
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            return Ok(Some(l.to_string()));
        }
    }
}

pub struct Rec<'a> {
    pub f: Vec<&'a str>,
}

impl<'a> Rec<'a> {
    pub fn parse(line: &'a str) -> Res<Rec<'a>> {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 8 {
            return Err("VCF record with fewer than 8 columns".to_string());
        }
        Ok(Rec { f })
    }
    pub fn chrom(&self) -> &'a str { self.f[0] }
    pub fn pos(&self) -> u64 { self.f[1].parse().unwrap_or(0) }
    pub fn raw_id(&self) -> &'a str { self.f[2] }
    pub fn reference(&self) -> &'a str { self.f[3] }
    pub fn alt(&self) -> &'a str { self.f[4] }
    pub fn info(&self, key: &str) -> Option<&'a str> {
        for item in self.f[7].split(';') {
            let mut kv = item.splitn(2, '=');
            if kv.next() == Some(key) {
                return Some(kv.next().unwrap_or(""));
            }
        }
        None
    }
    pub fn info_u64(&self, key: &str) -> Option<u64> {
        self.info(key).and_then(|v| v.split(',').next()).and_then(|v| v.trim_start_matches('-').parse().ok())
    }
    pub fn format_index(&self, key: &str) -> Option<usize> {
        self.f.get(8)?.split(':').position(|k| k == key)
    }
    pub fn sample_value(&self, sample: usize, idx: usize) -> Option<&'a str> {
        self.f.get(9 + sample)?.split(':').nth(idx)
    }
    /// The SV type: INFO/SVTYPE, else the symbolic ALT, else from the
    /// allele lengths of a written-out record (DEL, INS or SUB).
    pub fn sv_type(&self) -> String {
        let alt = self.alt();
        if alt.contains('[') || alt.contains(']') {
            return "BND".to_string();
        }
        if let Some(t) = self.info("SVTYPE") {
            if !t.is_empty() {
                return t.split(':').next().unwrap_or(t).to_string();
            }
        }
        if alt.starts_with('<') {
            let inner = alt.trim_start_matches('<').split(|c| c == '>' || c == ':').next().unwrap_or("");
            return inner.to_string();
        }
        let first_alt = alt.split(',').next().unwrap_or("");
        let (rl, al) = (self.reference().len(), first_alt.len());
        if al > rl {
            "INS".to_string()
        } else if al < rl {
            "DEL".to_string()
        } else {
            "SUB".to_string()
        }
    }
    /// The record's end on the reference: INFO/END, else from the allele.
    pub fn end(&self) -> u64 {
        if let Some(e) = self.info_u64("END") {
            return e.max(self.pos());
        }
        let rl = self.reference().len() as u64;
        self.pos() + rl.saturating_sub(1)
    }
    /// The record ID: the VCF ID, or chrom:pos:type:end when it is '.'.
    pub fn id(&self) -> String {
        let id = self.raw_id();
        if id.is_empty() || id == "." {
            format!("{}:{}:{}:{}", self.chrom(), self.pos(), self.sv_type(), self.end())
        } else {
            id.to_string()
        }
    }
}

/// The mate position of a breakend ALT such as N[chr2:12345[ .
pub fn mate(alt: &str) -> Option<(String, u64)> {
    let start = alt.find(|c| c == '[' || c == ']')?;
    let rest = &alt[start + 1..];
    let stop = rest.find(|c| c == '[' || c == ']')?;
    let (c, p) = rest[..stop].rsplit_once(':')?;
    Some((c.to_string(), p.parse().ok()?))
}

/// X, Y or AUTOSOMAL (PriVA's chromosome types).
pub fn chrom_type(chrom: &str) -> &'static str {
    match chrom.trim_start_matches("chr").to_ascii_uppercase().as_str() {
        "X" => "X",
        "Y" => "Y",
        _ => "AUTOSOMAL",
    }
}
