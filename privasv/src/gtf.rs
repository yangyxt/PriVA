//! Attributes of GTF and GFF3 lines, transcript IDs and exon numbers.

/// The value of a GTF attribute written as: key "value".
pub fn quoted<'a>(attributes: &'a str, key: &str) -> Option<&'a str> {
    let start = format!("{} \"", key);
    let rest = &attributes[attributes.find(&start)? + start.len()..];
    let value = &rest[..rest.find('"')?];
    if value.is_empty() { None } else { Some(value) }
}

/// The value of a GFF3 attribute written as: key=value.
pub fn gff<'a>(attributes: &'a str, key: &str) -> Option<&'a str> {
    attributes
        .split(';')
        .find_map(|s| s.strip_prefix(key).and_then(|v| v.strip_prefix('=')))
        .filter(|v| !v.is_empty())
}

/// The part after the first colon (GFF3 IDs are written "transcript:ENST...").
pub fn after_colon(id: &str) -> &str {
    id.split_once(':').map_or(id, |(_, b)| b)
}

/// An ID without its version.
pub fn bare(id: &str) -> &str {
    id.split('.').next().unwrap_or(id)
}

/// A transcript or mRNA line's attribute column, or None for other lines.
pub fn transcript_line<'a>(f: &[&'a str]) -> Option<&'a str> {
    if f.len() >= 9 && matches!(f[2], "transcript" | "mRNA") { Some(f[8]) } else { None }
}

/// The numbers of "a/n" (a, a, n) or "a-b/n" (a, b, n).
pub fn exon_range(text: &str) -> Option<(usize, usize, usize)> {
    let (range, total) = text.split_once('/')?;
    let (first, last) = range.split_once('-').unwrap_or((range, range));
    let digits = |s: &str| if !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()) { s.parse().ok() } else { None };
    Some((digits(first)?, digits(last)?, digits(total)?))
}
