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

    /// Find the nearest transcript on each side of `pos` for a truly
    /// intergenic variant — ANNOVAR always reports the two nearest flanking
    /// genes in Gene.refGene for an intergenic call, regardless of distance
    /// (verified against real output: a variant 34kb from the nearest gene
    /// still gets that gene's name + "dist=34365", not "NONE"). `query()`
    /// only returns transcripts overlapping a bounded window, so plain
    /// overlap lookups miss this — widen the search radius progressively
    /// instead of scanning the whole chromosome up front.
    pub fn nearest_flanking(&self, chrom: &str, pos: u32) -> (Option<&Transcript>, Option<&Transcript>) {
        const RADII: [u32; 5] = [10_000, 100_000, 1_000_000, 10_000_000, 50_000_000];
        let mut left: Option<&Transcript> = None;
        let mut right: Option<&Transcript> = None;
        for &r in &RADII {
            if left.is_some() && right.is_some() {
                break;
            }
            let candidates = self.query(chrom, pos.saturating_sub(r), pos.saturating_add(r));
            if left.is_none() {
                left = candidates.iter().filter(|t| t.tx_end < pos).max_by_key(|t| t.tx_end).copied();
            }
            if right.is_none() {
                right = candidates.iter().filter(|t| t.tx_start > pos).min_by_key(|t| t.tx_start).copied();
            }
        }
        (left, right)
    }

    pub fn transcript_count(&self) -> usize {
        self.transcripts.len()
    }

    pub fn chrom_count(&self) -> usize {
        self.lappers.len()
    }
}
