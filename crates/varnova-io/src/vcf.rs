use std::io::{self, BufRead, BufReader, Read};
use std::fs::File;
use std::path::Path;

use anyhow::{Context, Result};
use varnova_core::types::{SvType, Variant};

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
    /// Count of symbolic ALT alleles (<DEL>, <DUP>, etc.) skipped so far —
    /// these aren't annotated, and a silent skip would let a user believe
    /// every VCF row was processed. Logged via `report_skipped()` at EOF.
    skipped_symbolic: usize,
    /// When true, symbolic alleles are parsed as SVs (populating sv_type/sv_end/sv_len)
    /// instead of being silently skipped. Enabled by `enable_sv_parsing()`.
    include_symbolic: bool,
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
            skipped_symbolic: 0,
            include_symbolic: false,
        })
    }

    /// Enable SV parsing — symbolic ALT alleles (<DEL>, <DUP>, etc.) will be
    /// parsed into Variant records with sv_type/sv_end/sv_len populated instead
    /// of being skipped. Call this before the first `next_variant()`.
    pub fn enable_sv_parsing(&mut self) {
        self.include_symbolic = true;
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
                if self.skipped_symbolic > 0 {
                    log::warn!(
                        "{} symbolic ALT allele(s) (<DEL>, <DUP>, etc.) skipped — \
                         structural variants are not annotated by this engine",
                        self.skipped_symbolic
                    );
                }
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

            let chrom = varnova_core::types::normalize_chrom(fields[0]);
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

            // FORMAT+tumor sample fields, for per-allele VAF extraction below
            let fmt = fields.get(8).copied().unwrap_or("");
            let sample_col = 9 + self.tumor_sample_idx;
            let sample = fields.get(sample_col).copied().unwrap_or("");

            // expand multi-allelic: CTT→C,CT → two Variant records.
            // alt_idx tracks the position in the ORIGINAL (unfiltered) ALT list,
            // since AD/AF/VAF FORMAT values are indexed positionally against it
            // (ref, alt1, alt2, ...) — skipping symbolic alleles must not shift it.
            let alts: Vec<&str> = alt_field.split(',').collect();

            let mut first: Option<Variant> = None;
            for (alt_idx, alt) in alts.iter().enumerate() {
                let alt_uc = alt.to_uppercase();
                // Symbolic alleles (<DEL>, <DUP>, etc.): parse as SV when
                // enable_sv_parsing() is active; otherwise skip and count.
                if alt_uc.starts_with('<') {
                    if self.include_symbolic {
                        let sv_t = info.as_deref().and_then(SvType::from_info);
                        let sv_e = info.as_deref().and_then(|i| parse_info_u64(i, "END"));
                        let sv_l = info.as_deref().and_then(|i| parse_info_i64(i, "SVLEN"));
                        let sv_alt = alt_uc.trim_matches(|c| c == '<' || c == '>').to_string();
                        let sv_end_pos = sv_e.unwrap_or(pos as u64)
                            .min(u32::MAX as u64) as u32;
                        let v = Variant {
                            chrom:        chrom.clone(),
                            start:        pos,
                            end:          sv_end_pos,
                            ref_al:       ref_al.clone(),
                            alt_al:       sv_alt,
                            info:         info.clone(),
                            tumor_vaf:    None,
                            vcf_original: vcf_original.clone(),
                            sv_type:      sv_t,
                            sv_end:       sv_e,
                            sv_len:       sv_l,
                        };
                        if first.is_none() { first = Some(v); } else { self.pending.push(v); }
                    } else {
                        self.skipped_symbolic += 1;
                    }
                    continue;
                }
                if alt_uc == "." {
                    continue;
                }
                // VAF extraction from FORMAT+tumor sample (somatic mode only) —
                // computed per-allele so multi-allelic sites don't share one VAF.
                let tumor_vaf = if self.parse_vaf {
                    extract_vaf(fmt, sample, alt_idx)
                } else {
                    None
                };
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
                    sv_type:      None,
                    sv_end:       None,
                    sv_len:       None,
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
        // pure insertion — ANNOVAR anchors at the last matched ref base,
        // i.e. one position before the first non-matching base (trimmed_pos)
        let anchor = trimmed_pos - 1;
        return (anchor, anchor, "-".to_string(), alt_core.to_string());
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

/// Parse a u64 value from a VCF INFO field: `parse_info_u64("END=12345;…", "END")` → Some(12345)
fn parse_info_u64(info: &str, key: &str) -> Option<u64> {
    let prefix = [key, "="].concat();
    info.split(';')
        .find(|f| f.starts_with(&prefix))
        .and_then(|f| f[prefix.len()..].split(',').next())
        .and_then(|v| v.parse().ok())
}

/// Parse a signed i64 value from a VCF INFO field (SVLEN can be negative).
fn parse_info_i64(info: &str, key: &str) -> Option<i64> {
    let prefix = [key, "="].concat();
    info.split(';')
        .find(|f| f.starts_with(&prefix))
        .and_then(|f| f[prefix.len()..].split(',').next())
        .and_then(|v| v.parse().ok())
}

/// Extract tumor VAF from VCF FORMAT and sample fields, for a specific ALT
/// allele (`alt_idx` = 0-based index into the original comma-separated ALT
/// list — AD/AF/VAF FORMAT values are positionally indexed against that same
/// list, ref first, so multi-allelic sites must select per-allele, not reuse
/// one shared value across every emitted Variant).
///
/// Handles the four most common somatic caller conventions:
///   MuTect2 / GATK     : FORMAT=GT:AD:AF:DP  → AF field directly
///   Strelka2 / bcftools : FORMAT=GT:AD:DP:…   → compute alt_AD / total_AD
///   VarScan2            : FORMAT=GT:GQ:DP:RD:AD:FREQ:… → FREQ field (strip %)
///   DeepVariant / bcftools norm : FORMAT=GT:GQ:DP:AD:VAF:… → VAF field
///   Fallback            : GT-based (0/0→0.0, 0/1→0.5, 1/1→1.0)
pub fn extract_vaf(fmt: &str, sample: &str, alt_idx: usize) -> Option<f32> {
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
            // multi-allelic "0.12,0.03" — select this allele's value
            let parts: Vec<&str> = v.split(',').collect();
            let sel = parts.get(alt_idx).copied().or_else(|| parts.first().copied()).unwrap_or(v);
            if let Ok(f) = sel.parse::<f32>() {
                return Some(f.clamp(0.0, 1.0));
            }
        }
    }

    // 2. Direct VAF field (some bcftools / deepvariant outputs)
    if let Some(i) = find("VAF") {
        if let Some(v) = val(i) {
            let parts: Vec<&str> = v.split(',').collect();
            let sel = parts.get(alt_idx).copied().or_else(|| parts.first().copied()).unwrap_or(v);
            if let Ok(f) = sel.parse::<f32>() {
                return Some(f.clamp(0.0, 1.0));
            }
        }
    }

    // 3. FREQ field — VarScan2 style ("15.32%"); VarScan2 is biallelic-only
    if let Some(i) = find("FREQ") {
        if let Some(v) = val(i) {
            let stripped = v.trim_end_matches('%');
            if let Ok(f) = stripped.parse::<f32>() {
                return Some((f / 100.0).clamp(0.0, 1.0));
            }
        }
    }

    // 4. Compute from AD field — "ref_count,alt1_count,alt2_count,…"
    if let Some(i) = find("AD") {
        if let Some(v) = val(i) {
            let counts: Vec<u32> = v.split(',')
                .filter_map(|s| s.parse().ok())
                .collect();
            if counts.len() >= 2 {
                let total: u32 = counts.iter().sum();
                if total > 0 {
                    // this allele's count only (index alt_idx+1, ref is index 0)
                    let alt_count = counts.get(alt_idx + 1).copied().unwrap_or(0);
                    return Some(alt_count as f32 / total as f32);
                }
            }
        }
    }

    // 5. GT fallback — rough estimate when no depth info.
    // Counts alleles matching this ALT's GT index (alt_idx+1), not "any non-ref".
    if let Some(i) = find("GT") {
        if let Some(v) = val(i) {
            let sep = if v.contains('|') { '|' } else { '/' };
            let alleles: Vec<&str> = v.split(sep).collect();
            let n = alleles.len() as f32;
            let target = (alt_idx + 1).to_string();
            let alt_count = alleles.iter()
                .filter(|a| **a == target.as_str())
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_insertion_single_base_anchor() {
        // REF=A, ALT=ATG at pos 100 — common single-anchor VCF convention
        let (start, end, r, a) = normalize_vcf_alleles(100, "A", "ATG");
        assert_eq!((start, end), (100, 100));
        assert_eq!((r.as_str(), a.as_str()), ("-", "TG"));
    }

    #[test]
    fn test_insertion_multi_base_shared_prefix() {
        // REF=ATG, ALT=ATGCC at pos 100 — insertion of "CC" after the G at genomic 102
        let (start, end, r, a) = normalize_vcf_alleles(100, "ATG", "ATGCC");
        assert_eq!((start, end), (102, 102));
        assert_eq!((r.as_str(), a.as_str()), ("-", "CC"));
    }

    #[test]
    fn test_pure_deletion() {
        // REF=ATG, ALT=A at pos 100 — deletion of "TG" at genomic 101-102
        let (start, end, r, a) = normalize_vcf_alleles(100, "ATG", "A");
        assert_eq!((start, end), (101, 102));
        assert_eq!((r.as_str(), a.as_str()), ("TG", "-"));
    }

    #[test]
    fn test_snv() {
        let (start, end, r, a) = normalize_vcf_alleles(100, "A", "T");
        assert_eq!((start, end), (100, 100));
        assert_eq!((r.as_str(), a.as_str()), ("A", "T"));
    }

    #[test]
    fn test_vaf_multiallelic_ad_per_allele() {
        // tri-allelic: REF=A, ALT=C,G; AD=10,30,60 (ref,alt1,alt2), total=100
        let fmt = "GT:AD";
        let sample = "1/2:10,30,60";
        assert_eq!(extract_vaf(fmt, sample, 0), Some(0.30)); // ALT1 = C
        assert_eq!(extract_vaf(fmt, sample, 1), Some(0.60)); // ALT2 = G
    }

    #[test]
    fn test_vaf_multiallelic_af_per_allele() {
        let fmt = "GT:AF";
        let sample = "1/2:0.12,0.34";
        assert_eq!(extract_vaf(fmt, sample, 0), Some(0.12));
        assert_eq!(extract_vaf(fmt, sample, 1), Some(0.34));
    }

    #[test]
    fn test_vaf_biallelic_unaffected() {
        let fmt = "GT:AD";
        let sample = "0/1:70,30";
        assert_eq!(extract_vaf(fmt, sample, 0), Some(0.30));
    }
}
