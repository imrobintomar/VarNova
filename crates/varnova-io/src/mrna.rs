use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result};
use rustc_hash::FxHashMap;

/// In-memory mRNA sequence database loaded from ANNOVAR-format FASTA.
/// Keys are transcript IDs (NM_007294, NR_024540, etc.).
/// Each value is the full transcript sequence (5'UTR + CDS + 3'UTR).
pub struct MrnaDb {
    sequences: FxHashMap<String, Vec<u8>>,
}

impl MrnaDb {
    /// Load all sequences from an ANNOVAR mRNA FASTA file (289 MB → ~220 MB in RAM).
    /// Header format: >NM_XXXXX   Comment: ...
    pub fn load(path: &Path) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("cannot open mRNA FASTA: {}", path.display()))?;
        let reader = BufReader::with_capacity(1 << 20, file); // 1 MB buffer

        let mut sequences: FxHashMap<String, Vec<u8>> = FxHashMap::default();
        let mut cur_name = String::new();
        let mut cur_seq: Vec<u8> = Vec::with_capacity(4096);
        let mut cur_is_primary = true;

        for line in reader.lines() {
            let line = line?;
            let line = line.trim_end();
            if line.is_empty() {
                continue;
            }
            if line.starts_with('>') {
                // flush previous entry — but never let a non-primary-contig
                // entry (alt haplotype / fix patch / random scaffold) overwrite
                // a primary-chromosome entry for the same transcript ID. The
                // same RefSeq ID often appears on both (e.g. NM_001170820 on
                // both chr11 and chr11_KI270903v1_alt); ANNOVAR's own FASTA
                // even flags this ("occur more than once ... discordant
                // length"). Since lookups are by bare ID only (no locus), a
                // later non-primary entry silently overwriting the primary
                // one would corrupt codon-aware classification on the real
                // chromosome regardless of which locus is actually queried.
                if !cur_name.is_empty() && !cur_seq.is_empty()
                    && (cur_is_primary || !sequences.contains_key(&cur_name))
                {
                    sequences.insert(cur_name.clone(), std::mem::take(&mut cur_seq));
                }
                // parse transcript ID = first whitespace-delimited token after '>'
                cur_name = line[1..]
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string();
                cur_is_primary = locus_is_primary(line);
                cur_seq = Vec::with_capacity(4096);
            } else {
                cur_seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
            }
        }
        // flush last entry
        if !cur_name.is_empty() && !cur_seq.is_empty()
            && (cur_is_primary || !sequences.contains_key(&cur_name))
        {
            sequences.insert(cur_name, cur_seq);
        }

        log::info!(
            "mRNA DB loaded: {} transcripts from {}",
            sequences.len(),
            path.file_name().unwrap_or_default().to_str().unwrap_or("")
        );
        Ok(Self { sequences })
    }

    /// Look up a transcript sequence.
    /// Accepts names with ANNOVAR's multimap suffix (NM_007294#17#43044295 → NM_007294).
    pub fn get(&self, name: &str) -> Option<&[u8]> {
        // strip multimap suffix if present
        let base = name.split('#').next().unwrap_or(name);
        self.sequences.get(base).map(Vec::as_slice)
    }

    pub fn len(&self) -> usize {
        self.sequences.len()
    }

    /// Construct directly from a pre-built sequence map (used in tests).
    pub fn from_map(sequences: FxHashMap<String, Vec<u8>>) -> Self {
        Self { sequences }
    }
}

/// Best-effort check of whether a FASTA header line's embedded locus comment
/// (ANNOVAR format: "... leftmost exon at chrCONTIG:POS ...") refers to a
/// primary chromosome rather than an alt/fix/random contig. If the comment
/// can't be parsed (e.g. a non-ANNOVAR FASTA with no such comment), defaults
/// to true so behavior is unchanged for files without this annotation.
fn locus_is_primary(header: &str) -> bool {
    let Some(at_idx) = header.find(" at chr") else { return true };
    let rest = &header[at_idx + 4..]; // skip " at "
    let Some(colon_idx) = rest.find(':') else { return true };
    let contig = &rest[3..colon_idx]; // skip "chr"
    let contig = contig.strip_suffix("MT").map(|_| "M").unwrap_or(contig);
    matches!(contig, "X" | "Y" | "M") || contig.parse::<u32>().map_or(false, |n| (1..=22).contains(&n))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_locus_is_primary() {
        assert!(locus_is_primary(">NM_001170820 Comment: this sequence (leftmost exon at chr11:1732405) ..."));
        assert!(!locus_is_primary(">NM_001170820 Comment: this sequence (leftmost exon at chr11_KI270903v1_alt:206151) ..."));
        assert!(locus_is_primary(">NM_TEST no locus comment at all"));
        assert!(locus_is_primary(">NM_MITO Comment: this sequence (leftmost exon at chrMT:100) ..."));
        assert!(!locus_is_primary(">NM_FIX Comment: this sequence (leftmost exon at chr1_KN196480v1_fix:100) ..."));
    }
}
