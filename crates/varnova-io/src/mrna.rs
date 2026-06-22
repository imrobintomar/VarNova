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

        for line in reader.lines() {
            let line = line?;
            let line = line.trim_end();
            if line.is_empty() {
                continue;
            }
            if line.starts_with('>') {
                // flush previous entry
                if !cur_name.is_empty() && !cur_seq.is_empty() {
                    sequences.insert(cur_name.clone(), std::mem::take(&mut cur_seq));
                }
                // parse transcript ID = first whitespace-delimited token after '>'
                cur_name = line[1..]
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string();
                cur_seq = Vec::with_capacity(4096);
            } else {
                cur_seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
            }
        }
        // flush last entry
        if !cur_name.is_empty() && !cur_seq.is_empty() {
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
