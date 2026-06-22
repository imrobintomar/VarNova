use std::io::{self, BufRead, BufReader, Read};
use std::fs::File;
use std::path::Path;

use anyhow::{Context, Result};
use varnova_core::types::Variant;

/// Box<dyn Read> so we can accept both File and Stdin
type AnyReader = BufReader<Box<dyn Read + Send>>;

pub struct VcfReader {
    reader:   AnyReader,
    pub samples: Vec<String>,
    line_buf: String,
    pub passthrough_headers: Vec<String>,
    /// 0-based index of the tumor sample column (fields[9 + tumor_sample_idx]).
    /// Default 0 = first sample. Set via set_tumor_sample() before reading.
    pub tumor_sample_idx: usize,
    /// When true, parse FORMAT+sample fields to populate Variant::tumor_vaf.
    pub parse_vaf: bool,
    /// Buffer for multi-allelic expansion — holds pending ALT alleles
    pending:  Vec<Variant>,
}

impl VcfReader {
    /// Open from a file path. Pass "-" to read from stdin.
    pub fn open(path: &Path) -> Result<Self> {
        let boxed: Box<dyn Read + Send> = if path.as_os_str() == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path)
                .with_context(|| format!("cannot open VCF: {}", path.display()))?)
        };
        let reader = BufReader::new(boxed);
        Self::from_reader(reader)
    }

    fn from_reader(mut reader: AnyReader) -> Result<Self> {

        let mut samples = Vec::new();
        let mut passthrough_headers: Vec<String> = Vec::new();
        let mut line_buf = String::new();

        // scan header lines
        loop {
            line_buf.clear();
            let n = reader.read_line(&mut line_buf)?;
            if n == 0 { break; }
            let trimmed = line_buf.trim_end();
            if trimmed.starts_with("##") { continue; }
            if trimmed.starts_with('#') {
                // #CHROM POS ID REF ALT QUAL FILTER INFO [FORMAT [samples...]]
                let fields: Vec<&str> = trimmed.split('\t').collect();
                if fields.len() > 9 {
                    samples = fields[9..].iter().map(|s| s.to_string()).collect();
                }
                // passthrough headers = col 2 onwards: ID QUAL FILTER INFO FORMAT samples
                if fields.len() > 2 {
                    passthrough_headers = fields[2..].iter().map(|s| {
                        s.trim_start_matches('#').to_string()
                    }).collect();
                }
                break;
            }
        }

        line_buf.clear();
        Ok(Self {
            reader,
            samples,
            line_buf,
            passthrough_headers,
            tumor_sample_idx: 0,
            parse_vaf: false,
            pending: Vec::new(),
        })
    }

    /// Enable VAF parsing from FORMAT+sample fields (somatic mode).
    pub fn enable_vaf_parsing(&mut self, tumor_sample: Option<&str>) {
        self.parse_vaf = true;
        if let Some(name) = tumor_sample {
            if let Ok(idx) = name.parse::<usize>() {
                self.tumor_sample_idx = idx;
            } else if let Some(pos) = self.samples.iter().position(|s| s == name) {
                self.tumor_sample_idx = pos;
            } else {
                log::warn!(
                    "tumor sample '{}' not found in VCF; known samples: [{}]; using first",
                    name, self.samples.join(", ")
                );
            }
        }
    }

    /// Returns the next variant (one per ALT allele for multi-allelics), or None at EOF.
    /// Multi-allelic records (e.g. REF=CTT, ALT=C,CT) emit one Variant per ALT.
    pub fn next_variant(&mut self) -> Result<Option<Variant>> {
        // drain pending multi-allelic expansions first
        if !self.pending.is_empty() {
            return Ok(Some(self.pending.remove(0)));
        }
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

            // split with no limit to capture all sample columns for passthrough
            let fields: Vec<&str> = line.split('\t').collect();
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

            // original VCF fields from col 3 onwards (ID QUAL FILTER INFO FORMAT samples)
            // stored for --passthrough output
            let vcf_original = if fields.len() > 2 {
                Some(fields[2..].join("\t"))
            } else {
                None
            };

            // VAF extraction from FORMAT+tumor sample (somatic mode only)
            let tumor_vaf = if self.parse_vaf {
                let fmt = fields.get(8).copied().unwrap_or("");
                let sample_col = 9 + self.tumor_sample_idx;
                let sample = fields.get(sample_col).copied().unwrap_or("");
                extract_vaf(fmt, sample)
            } else {
                None
            };

            // expand multi-allelic: CTT→C,CT → two Variant records
            let alts: Vec<&str> = alt_field.split(',').collect();

            let mut first: Option<Variant> = None;
            for alt in &alts {
                let alt_uc = alt.to_uppercase();
                // skip symbolic alleles (<DEL>, <DUP>, .)
                if alt_uc.starts_with('<') || alt_uc == "." {
                    continue;
                }
                let (start, end, ref_norm, alt_norm) =
                    normalize_vcf_alleles(pos, &ref_al, &alt_uc);
                let v = Variant {
                    chrom:        chrom.clone(),
                    start,
                    end,
                    ref_al:       ref_norm,
                    alt_al:       alt_norm,
                    info:         info.clone(),
                    tumor_vaf,
                    vcf_original: vcf_original.clone(),
                };
                if first.is_none() {
                    first = Some(v);
                } else {
                    self.pending.push(v);
                }
            }

            if let Some(v) = first {
                return Ok(Some(v));
            }
            // all alts were symbolic — skip to next line
        }
    }
}

/// Convert VCF 1-based POS + REF/ALT to ANNOVAR-style coordinates.
///
/// Left-trim shared prefix bases (VCF anchor base convention) then apply
/// ANNOVAR's indel representation:
///   insertion  → start=end=pos_after_anchor, ref="-", alt=inserted_bases
///   deletion   → start=first_deleted, end=last_deleted, ref=deleted, alt="-"
///   SNV/MNV    → start=pos, end=pos+len-1, ref/alt unchanged
fn normalize_vcf_alleles(
    pos: u32,
    ref_al: &str,
    alt_al: &str,
) -> (u32, u32, String, String) {
    // left-trim shared prefix (VCF anchor base)
    let shared = ref_al
        .bytes()
        .zip(alt_al.bytes())
        .take_while(|(r, a)| r == a)
        .count();

    let trimmed_pos = pos + shared as u32;
    let ref_trim    = &ref_al[shared..];
    let alt_trim    = &alt_al[shared..];

    // right-trim shared suffix
    let shared_sfx = ref_trim
        .bytes()
        .rev()
        .zip(alt_trim.bytes().rev())
        .take_while(|(r, a)| r == a)
        .count();
    let ref_core = &ref_trim[..ref_trim.len() - shared_sfx];
    let alt_core = &alt_trim[..alt_trim.len() - shared_sfx];

    if ref_core.is_empty() && alt_core.is_empty() {
        // degenerate: fully identical after trimming
        return (trimmed_pos, trimmed_pos, ref_al.to_string(), alt_al.to_string());
    }

    if ref_core.len() == alt_core.len() {
        // SNV or MNV
        let end = trimmed_pos + ref_core.len() as u32 - 1;
        return (trimmed_pos, end, ref_core.to_string(), alt_core.to_string());
    }

    if ref_core.is_empty() {
        // pure insertion — use anchor position (pos) to match ANNOVAR convention
        return (pos, pos, "-".to_string(), alt_core.to_string());
    }

    if alt_core.is_empty() {
        // pure deletion after trimming
        let end = trimmed_pos + ref_core.len() as u32 - 1;
        return (trimmed_pos, end, ref_core.to_string(), "-".to_string());
    }

    // complex indel (substitution of different lengths)
    let end = trimmed_pos + ref_core.len() as u32 - 1;
    (trimmed_pos, end, ref_core.to_string(), alt_core.to_string())
}

/// Extract tumor VAF from VCF FORMAT and sample fields.
///
/// Handles the four most common somatic caller conventions:
///   MuTect2 / GATK     : FORMAT=GT:AD:AF:DP  → AF field directly
///   Strelka2 / bcftools : FORMAT=GT:AD:DP:…   → compute alt_AD / total_AD
///   VarScan2            : FORMAT=GT:GQ:DP:RD:AD:FREQ:… → FREQ field (strip %)
///   DeepVariant / bcftools norm : FORMAT=GT:GQ:DP:AD:VAF:… → VAF field
///   Fallback            : GT-based (0/0→0.0, 0/1→0.5, 1/1→1.0)
pub fn extract_vaf(fmt: &str, sample: &str) -> Option<f32> {
    if fmt.is_empty() || sample.is_empty() || sample == "." {
        return None;
    }

    let fmt_keys: Vec<&str> = fmt.split(':').collect();
    let smp_vals: Vec<&str> = sample.split(':').collect();

    // helper: find index of a FORMAT key (case-insensitive)
    let find = |key: &str| -> Option<usize> {
        fmt_keys.iter().position(|k| k.eq_ignore_ascii_case(key))
    };
    let val = |idx: usize| -> Option<&str> {
        smp_vals.get(idx).copied().filter(|v| !v.is_empty() && *v != ".")
    };

    // 1. Direct AF field (MuTect2, DeepSomatic)
    if let Some(i) = find("AF") {
        if let Some(v) = val(i) {
            // may be multi-allelic "0.12,0.03" — take first alt
            let first = v.split(',').next().unwrap_or(v);
            if let Ok(f) = first.parse::<f32>() {
                return Some(f.clamp(0.0, 1.0));
            }
        }
    }

    // 2. Direct VAF field (some bcftools / deepvariant outputs)
    if let Some(i) = find("VAF") {
        if let Some(v) = val(i) {
            let first = v.split(',').next().unwrap_or(v);
            if let Ok(f) = first.parse::<f32>() {
                return Some(f.clamp(0.0, 1.0));
            }
        }
    }

    // 3. FREQ field — VarScan2 style ("15.32%")
    if let Some(i) = find("FREQ") {
        if let Some(v) = val(i) {
            let stripped = v.trim_end_matches('%');
            if let Ok(f) = stripped.parse::<f32>() {
                return Some((f / 100.0).clamp(0.0, 1.0));
            }
        }
    }

    // 4. Compute from AD field — "ref_count,alt_count[,alt2_count,…]"
    if let Some(i) = find("AD") {
        if let Some(v) = val(i) {
            let counts: Vec<u32> = v.split(',')
                .filter_map(|s| s.parse().ok())
                .collect();
            if counts.len() >= 2 {
                let total: u32 = counts.iter().sum();
                if total > 0 {
                    // sum of all alt allele counts / total
                    let alt_total: u32 = counts[1..].iter().sum();
                    return Some(alt_total as f32 / total as f32);
                }
            }
        }
    }

    // 5. GT fallback — rough estimate when no depth info
    if let Some(i) = find("GT") {
        if let Some(v) = val(i) {
            let sep = if v.contains('|') { '|' } else { '/' };
            let alleles: Vec<&str> = v.split(sep).collect();
            let n = alleles.len() as f32;
            let alt_count = alleles.iter()
                .filter(|a| **a != "0" && **a != "." && !a.is_empty())
                .count() as f32;
            if n > 0.0 {
                return Some(alt_count / n);
            }
        }
    }

    None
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
