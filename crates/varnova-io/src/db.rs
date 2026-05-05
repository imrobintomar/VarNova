use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result};
use memmap2::Mmap;
use rustc_hash::FxHashMap;

/// Bin index entry: byte range [start, end) in the main DB file.
#[derive(Debug, Clone, Copy)]
struct BinRange {
    start: u64,
    end:   u64,
}

/// Fast database lookup using the ANNOVAR .idx bin index + memory-mapped main file.
///
/// Memory usage: only the .idx file loaded into RAM (~16 MB for gnomAD).
/// The main DB file (18–96 GB) is memory-mapped — the OS pages in only the
/// bins actually queried, not the whole file.
///
/// Accuracy: identical to scanning the full file. Same records, same matching.
pub struct DbLookup {
    mmap:     Mmap,
    /// (chrom, bin_start) → byte range in mmap
    bin_index: FxHashMap<(String, u32), BinRange>,
    bin_size:  u32,
    /// fallback: full scan when no .idx available
    full_index: Option<FxHashMap<String, Vec<(u32, u64)>>>,
}

impl DbLookup {
    /// Open a DB file. Automatically uses the .idx sidecar if it exists,
    /// otherwise falls back to building a minimal in-memory position index.
    pub fn open(path: &Path) -> Result<Self> {
        let idx_path = {
            let mut p = path.to_path_buf();
            let name = p.file_name().unwrap().to_str().unwrap().to_string();
            p.set_file_name(format!("{name}.idx"));
            p
        };

        let file = File::open(path)
            .with_context(|| format!("cannot open DB: {}", path.display()))?;
        let mmap = unsafe { Mmap::map(&file) }
            .with_context(|| format!("cannot mmap DB: {}", path.display()))?;

        if idx_path.exists() {
            log::info!(
                "  using .idx for {} ({:.1} MB)",
                path.file_name().unwrap().to_str().unwrap(),
                idx_path.metadata().map(|m| m.len() as f64 / 1_048_576.0).unwrap_or(0.0)
            );
            let (bin_index, bin_size) = load_idx(&idx_path)?;
            Ok(Self { mmap, bin_index, bin_size, full_index: None })
        } else {
            log::warn!(
                "no .idx for {} — building in-memory index (slow, high RAM)",
                path.file_name().unwrap().to_str().unwrap()
            );
            let full_index = build_full_index(&mmap);
            Ok(Self {
                mmap,
                bin_index: FxHashMap::default(),
                bin_size: 0,
                full_index: Some(full_index),
            })
        }
    }

    /// Look up all DB records matching (chrom, pos).
    /// Accuracy is identical regardless of which index path is used.
    pub fn lookup(&self, chrom: &str, pos: u32) -> Vec<DbRecord> {
        let chrom_key = chrom.trim_start_matches("chr");

        if let Some(ref fi) = self.full_index {
            return self.lookup_full(fi, chrom_key, pos);
        }
        self.lookup_idx(chrom_key, pos)
    }

    // ── .idx-based lookup ────────────────────────────────────────────────────

    fn lookup_idx(&self, chrom: &str, pos: u32) -> Vec<DbRecord> {
        let bin = (pos / self.bin_size) * self.bin_size;
        let range = match self.bin_index.get(&(chrom.to_string(), bin)) {
            Some(r) => *r,
            None    => return vec![],
        };

        let slice = &self.mmap[range.start as usize .. range.end as usize];
        self.scan_slice(slice, pos)
    }

    // ── full in-memory index lookup (fallback) ────────────────────────────────

    fn lookup_full(
        &self,
        index: &FxHashMap<String, Vec<(u32, u64)>>,
        chrom: &str,
        pos: u32,
    ) -> Vec<DbRecord> {
        let entries = match index.get(chrom) {
            Some(e) => e,
            None    => return vec![],
        };
        let idx = entries.partition_point(|e| e.0 < pos);
        let mut results = Vec::new();
        for &(entry_pos, byte_offset) in &entries[idx..] {
            if entry_pos != pos { break; }
            if let Some(line) = self.get_line(byte_offset) {
                if let Some(record) = DbRecord::parse(line) {
                    results.push(record);
                }
            }
        }
        results
    }

    // ── helpers ───────────────────────────────────────────────────────────────

    fn scan_slice(&self, slice: &[u8], target_pos: u32) -> Vec<DbRecord> {
        let mut results = Vec::new();
        for line in slice.split(|&b| b == b'\n') {
            if line.is_empty() || line[0] == b'#' {
                continue;
            }
            // fast pos pre-check before full parse
            if let Some(pos) = quick_pos(line) {
                if pos == target_pos {
                    if let Some(record) = DbRecord::parse(line) {
                        results.push(record);
                    }
                }
            }
        }
        results
    }

    fn get_line(&self, offset: u64) -> Option<&[u8]> {
        let start = offset as usize;
        if start >= self.mmap.len() { return None; }
        let end = self.mmap[start..]
            .iter()
            .position(|&b| b == b'\n')
            .map(|p| start + p)
            .unwrap_or(self.mmap.len());
        Some(&self.mmap[start..end])
    }
}

// ── .idx loader ───────────────────────────────────────────────────────────────

fn load_idx(path: &Path) -> Result<(FxHashMap<(String, u32), BinRange>, u32)> {
    let file = File::open(path)
        .with_context(|| format!("cannot open .idx: {}", path.display()))?;
    let reader = BufReader::new(file);

    let mut bin_size = 1000u32; // ANNOVAR default
    let mut map: FxHashMap<(String, u32), BinRange> = FxHashMap::default();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with("#BIN") {
            // #BIN <bin_size> <file_size>
            if let Some(size_s) = line.split_whitespace().nth(1) {
                bin_size = size_s.parse().unwrap_or(1000);
            }
            continue;
        }
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }

        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 4 { continue; }

        let chrom      = parts[0].trim_start_matches("chr").to_string();
        let bin_start: u32 = match parts[1].parse() { Ok(v) => v, Err(_) => continue };
        let offset_s: u64  = match parts[2].parse() { Ok(v) => v, Err(_) => continue };
        let offset_e: u64  = match parts[3].parse() { Ok(v) => v, Err(_) => continue };

        map.insert((chrom, bin_start), BinRange { start: offset_s, end: offset_e });
    }

    log::debug!("  .idx loaded: {} bins, bin_size={}", map.len(), bin_size);
    Ok((map, bin_size))
}

// ── fallback: build position index from raw file ──────────────────────────────

fn build_full_index(mmap: &Mmap) -> FxHashMap<String, Vec<(u32, u64)>> {
    let mut index: FxHashMap<String, Vec<(u32, u64)>> = FxHashMap::default();
    let mut offset: u64 = 0;
    for line in mmap.split(|&b| b == b'\n') {
        let line_len = line.len() as u64 + 1;
        if !line.is_empty() && line[0] != b'#' {
            if let Some((chrom, pos)) = parse_chrom_pos(line) {
                index.entry(chrom).or_default().push((pos, offset));
            }
        }
        offset += line_len;
    }
    for v in index.values_mut() {
        v.sort_unstable_by_key(|e| e.0);
    }
    index
}

// ── byte-level helpers ────────────────────────────────────────────────────────

/// Extract position (field 2) from a raw line without allocating.
fn quick_pos(line: &[u8]) -> Option<u32> {
    let mut fields = line.splitn(3, |&b| b == b'\t');
    fields.next()?; // chrom
    let pos_bytes = fields.next()?;
    std::str::from_utf8(pos_bytes).ok()?.trim().parse().ok()
}

fn parse_chrom_pos(line: &[u8]) -> Option<(String, u32)> {
    let mut fields = line.splitn(3, |&b| b == b'\t');
    let chrom = std::str::from_utf8(fields.next()?).ok()?;
    let pos_s = std::str::from_utf8(fields.next()?).ok()?;
    let pos: u32 = pos_s.trim().parse().ok()?;
    Some((chrom.trim_start_matches("chr").to_string(), pos))
}

// ── DbRecord ──────────────────────────────────────────────────────────────────

#[derive(Debug, Clone)]
pub struct DbRecord {
    pub chrom:  String,
    pub start:  u32,
    pub end:    u32,
    pub ref_al: String,
    pub alt_al: String,
    pub score:  String,
    pub extra:  Vec<String>,
}

impl DbRecord {
    fn parse(line: &[u8]) -> Option<Self> {
        let s = std::str::from_utf8(line).ok()?;
        let mut fields = s.split('\t');
        let chrom  = fields.next()?.trim_start_matches("chr").to_string();
        let start  = fields.next()?.parse().ok()?;
        let end    = fields.next()?.parse().ok()?;
        let ref_al = fields.next()?.to_string();
        let alt_al = fields.next()?.to_string();
        let score  = fields.next().unwrap_or(".").to_string();
        let extra  = fields.map(str::to_string).collect();
        Some(Self { chrom, start, end, ref_al, alt_al, score, extra })
    }
}
