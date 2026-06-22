use rust_lapper::{Interval, Lapper};
use rustc_hash::FxHashMap;
use crate::types::Transcript;

type Iv = Interval<u32, usize>; // value = index into transcript Vec

/// O(log n) overlap-based genome index — replaces ANNOVAR's bin hash
pub struct GenomeIndex {
    transcripts: Vec<Transcript>,
    /// chrom → Lapper of transcript index positions
    lappers: FxHashMap<String, Lapper<u32, usize>>,
}

impl GenomeIndex {
    pub fn build(transcripts: Vec<Transcript>) -> Self {
        let mut chrom_ivs: FxHashMap<String, Vec<Iv>> = FxHashMap::default();

        for (idx, tx) in transcripts.iter().enumerate() {
            let iv = Iv {
                start: tx.tx_start.saturating_sub(1), // convert to 0-based half-open
                stop:  tx.tx_end,
                val:   idx,
            };
            chrom_ivs
                .entry(tx.chrom.clone())
                .or_default()
                .push(iv);
        }

        let lappers = chrom_ivs
            .into_iter()
            .map(|(chrom, ivs)| (chrom, Lapper::new(ivs)))
            .collect();

        Self { transcripts, lappers }
    }

    /// Return all transcripts overlapping [start, end] (1-based, inclusive)
    pub fn query(&self, chrom: &str, start: u32, end: u32) -> Vec<&Transcript> {
        let chrom_key = crate::types::normalize_chrom(chrom);
        let lapper = match self.lappers.get(chrom_key.as_str()) {
            Some(l) => l,
            None => return vec![],
        };

        lapper
            .find(start.saturating_sub(1), end) // convert to 0-based half-open
            .map(|iv| &self.transcripts[iv.val])
            .collect()
    }

    pub fn transcript_count(&self) -> usize {
        self.transcripts.len()
    }

    pub fn chrom_count(&self) -> usize {
        self.lappers.len()
    }
}
