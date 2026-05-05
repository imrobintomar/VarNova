use std::io::{BufRead, BufReader};
use std::fs::File;
use std::path::Path;

use anyhow::{Context, Result};
use varnova_core::types::Variant;

pub struct VcfReader {
    reader: BufReader<File>,
    pub samples: Vec<String>,
    line_buf: String,
}

impl VcfReader {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("cannot open VCF: {}", path.display()))?;
        let mut reader = BufReader::new(file);

        let mut samples = Vec::new();
        let mut line_buf = String::new();

        // scan header lines
        loop {
            line_buf.clear();
            let n = reader.read_line(&mut line_buf)?;
            if n == 0 {
                break;
            }
            let trimmed = line_buf.trim_end();
            if trimmed.starts_with("##") {
                continue;
            }
            if trimmed.starts_with('#') {
                // #CHROM line
                let fields: Vec<&str> = trimmed.splitn(10, '\t').collect();
                if fields.len() > 9 {
                    samples = fields[9..].iter().map(|s| s.to_string()).collect();
                }
                break;
            }
        }

        line_buf.clear();
        Ok(Self { reader, samples, line_buf })
    }

    /// Returns the next variant, or None at EOF.
    /// Skips comment and empty lines.
    pub fn next_variant(&mut self) -> Result<Option<Variant>> {
        loop {
            self.line_buf.clear();
            let n = self.reader.read_line(&mut self.line_buf)?;
            if n == 0 {
                return Ok(None);
            }
            let line = self.line_buf.trim_end();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }

            let fields: Vec<&str> = line.splitn(9, '\t').collect();
            if fields.len() < 5 {
                continue;
            }

            let chrom = fields[0].trim_start_matches("chr").to_string();
            let pos: u32 = fields[1]
                .parse()
                .with_context(|| format!("bad POS in VCF line: {line}"))?;
            let ref_al = fields[3].to_uppercase();
            let alt_field = fields[4];
            let info = fields.get(7).map(|s| s.to_string());

            // handle multi-allelic: split on comma, emit first alt
            let alt_al = alt_field
                .split(',')
                .next()
                .unwrap_or(".")
                .to_uppercase();

            // skip symbolic alleles (<DEL>, <DUP>, etc.)
            if alt_al.starts_with('<') {
                continue;
            }

            let (start, end, ref_norm, alt_norm) =
                normalize_vcf_alleles(pos, &ref_al, &alt_al);

            return Ok(Some(Variant {
                chrom,
                start,
                end,
                ref_al: ref_norm,
                alt_al: alt_norm,
                info,
            }));
        }
    }
}

/// Convert VCF 1-based POS + REF/ALT to ANNOVAR-style coordinates.
/// VCF is left-aligned; ANNOVAR uses different conventions for indels.
fn normalize_vcf_alleles(
    pos: u32,
    ref_al: &str,
    alt_al: &str,
) -> (u32, u32, String, String) {
    if ref_al.len() == alt_al.len() {
        // SNV or MNV (block substitution)
        let end = pos + ref_al.len() as u32 - 1;
        return (pos, end, ref_al.to_string(), alt_al.to_string());
    }

    if ref_al.len() < alt_al.len() {
        // insertion: remove shared prefix
        let ins = &alt_al[ref_al.len()..];
        // ANNOVAR: start = end = pos, ref = '-', alt = inserted bases
        return (pos, pos, "-".to_string(), ins.to_string());
    }

    // deletion: remove shared prefix
    let del = &ref_al[alt_al.len()..];
    let start = pos + alt_al.len() as u32;
    let end   = start + del.len() as u32 - 1;
    (start, end, del.to_string(), "-".to_string())
}

/// Simpler: read whole VCF into a Vec<Variant> (for small files / testing)
pub fn read_vcf(path: &Path) -> Result<Vec<Variant>> {
    let mut reader = VcfReader::open(path)?;
    let mut variants = Vec::new();
    while let Some(v) = reader.next_variant()? {
        variants.push(v);
    }
    Ok(variants)
}
