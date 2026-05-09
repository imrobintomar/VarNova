use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result};
use memmap2::Mmap;
use rustc_hash::FxHashMap;

use crate::binary_idx::{BinaryIndex, build_from_txt};
pub use crate::binary_idx::build_from_annovar_idx;

#[derive(Debug, Clone, Copy)]
struct BinRange {
    start: u64,
    end:   u64,
}

/// Index backend — determines how bin lookups are performed.
enum IndexBackend {
    /// Self-contained .vnidx v2: index + data embedded, .txt NOT needed at runtime
    SelfContained(BinaryIndex),
    /// Index-only .vnidx v1: binary mmap index, still reads .txt for data
    IndexOnly(BinaryIndex),
    /// Legacy: ANNOVAR .idx loaded into HashMap (high RAM)
    HashMap { index: FxHashMap<(String, u32), BinRange>, bin_size: u32 },
    /// Fallback: full scan
    FullScan(FxHashMap<String, Vec<(u32, u64)>>),
}

/// One-entry block cache — reuses the last accessed bin.
/// For sorted VCF input, consecutive variants often share the same bin,
/// making this cache hit ~60-80% of the time and eliminating most disk seeks.
struct BlockCache {
    chrom: String,
    bin:   u32,
    records: Vec<DbRecord>,
}

/// Fast database lookup — auto-selects the best available index:
///   1. .vnidx v2 in cache_dir (self-contained, ~0 RAM, .txt NOT needed)
///   2. .vnidx v1 alongside .txt (index-only, less RAM, still reads .txt)
///   3. .idx → HashMap (high RAM)
///   4. Full scan (very slow)
pub struct DbLookup {
    mmap:    Option<Mmap>,
    backend: IndexBackend,
    pub headers: Vec<String>,
    /// Single-entry block cache — eliminates repeated disk reads for same bin
    cache:   Option<BlockCache>,
}

impl DbLookup {
    /// Open a DB file. Checks `cache_dir` for a self-contained .vnidx first.
    /// Pass `cache_dir = None` to skip cache lookup.
    pub fn open_with_cache(path: &Path, cache_dir: Option<&Path>) -> Result<Self> {
        let name = path.file_name().unwrap().to_str().unwrap().to_string();

        // ── 1. self-contained .vnidx in cache dir (best: no .txt needed) ─────
        if let Some(cdir) = cache_dir {
            let vnidx2 = cdir.join(format!("{name}.vnidx"));
            if vnidx2.exists() {
                match BinaryIndex::open(&vnidx2) {
                    Ok(bidx) => {
                        let headers = bidx.headers.clone();
                        return Ok(Self {
                            mmap: None,
                            backend: IndexBackend::SelfContained(bidx),
                            headers,
                            cache: None,
                        });
                    }
                    Err(e) => log::warn!("cannot use .vnidx cache: {e}, falling back"),
                }
            }
        }

        // ── need .txt mmap for all other backends ─────────────────────────────
        let file = File::open(path)
            .with_context(|| format!("cannot open DB: {}", path.display()))?;
        let mmap = unsafe { Mmap::map(&file) }
            .with_context(|| format!("cannot mmap DB: {}", path.display()))?;
        let headers = parse_headers(&mmap);

        // ── 2. ANNOVAR .idx → HashMap (preferred when .idx is small) ────────────
        // Rule: if .idx < 200 MB → HashMap is faster (O(1) RAM, no disk I/O)
        //       if .idx ≥ 200 MB → IndexOnly binary search is better (less RAM)
        let idx_path = path.with_file_name(format!("{name}.idx"));
        let idx_mb = idx_path.metadata()
            .map(|m| m.len() as f64 / 1_048_576.0).unwrap_or(f64::MAX);

        if idx_path.exists() && idx_mb < 1000.0 {
            log::info!("  using HashMap for {} ({:.1} MB .idx → fast O(1) lookups)", name, idx_mb);
            let (index, bin_size) = load_idx(&idx_path)?;
            return Ok(Self { mmap: Some(mmap), backend: IndexBackend::HashMap { index, bin_size }, headers, cache: None });
        }

        // ── 3. index-only .vnidx alongside .txt (large .idx → binary search) ──
        let vnidx1 = path.with_file_name(format!("{name}.vnidx"));
        if vnidx1.exists() {
            if let Ok(bidx) = BinaryIndex::open(&vnidx1) {
                let hdrs = if bidx.headers.is_empty() { headers.clone() } else { bidx.headers.clone() };
                return Ok(Self { mmap: Some(mmap), backend: IndexBackend::IndexOnly(bidx), cache: None, headers: hdrs });
            }
        }

        // ── 4. ANNOVAR .idx → HashMap (large .idx, high RAM but only option) ────
        if idx_path.exists() {
            let idx_mb2 = idx_path.metadata().map(|m| m.len() as f64 / 1_048_576.0).unwrap_or(0.0);
            log::info!("  using .idx for {} ({:.1} MB → loads into RAM)", name, idx_mb2);
            log::info!("  TIP: 'varnova convert {}' builds self-contained .vnidx → ~0 RAM",
                       path.display());
            let (index, bin_size) = load_idx(&idx_path)?;
            return Ok(Self { mmap: Some(mmap), backend: IndexBackend::HashMap { index, bin_size }, headers, cache: None });
        }

        // ── 4. full scan ──────────────────────────────────────────────────────
        log::warn!("no index for {name} — full scan. Run 'varnova convert {}'", path.display());
        let fi = build_full_index(&mmap);
        Ok(Self { mmap: Some(mmap), backend: IndexBackend::FullScan(fi), headers, cache: None })
    }

    /// Open without cache dir (backward compatible).
    pub fn open(path: &Path) -> Result<Self> {
        Self::open_with_cache(path, None)
    }

    /// True when all lookups are served from RAM (HashMap) with no disk I/O.
    /// Used to decide whether parallel or sequential querying is faster.
    pub fn is_in_memory(&self) -> bool {
        matches!(&self.backend, IndexBackend::HashMap { .. } | IndexBackend::FullScan(_))
    }

    /// Resolve a column specification string into 0-based column indices into DbRecord.
    ///
    /// Spec format (comma-separated): column names or 1-based numbers.
    /// Column 6 = score (index 0 in our terms), column 7 = extra[0], etc.
    ///
    /// Returns Vec of (output_label, source_index) where source_index maps to:
    ///   0       → record.score
    ///   1..N    → record.extra[N-1]
    pub fn resolve_columns(&self, spec: &str) -> Vec<(String, usize)> {
        spec.split(',')
            .filter(|s| !s.trim().is_empty())
            .filter_map(|part| {
                let part = part.trim();
                // try numeric first (1-based column number)
                if let Ok(n) = part.parse::<usize>() {
                    if n >= 6 {
                        return Some((part.to_string(), n - 6)); // 0-based: col6→idx0
                    }
                    return None;
                }
                // try name lookup in headers
                if let Some(pos) = self.headers.iter().position(|h| {
                    h.trim_start_matches('#').eq_ignore_ascii_case(part)
                }) {
                    if pos >= 5 {
                        return Some((part.to_string(), pos - 5)); // headers[5]=score→idx0
                    }
                }
                None
            })
            .collect()
    }

    /// Extract selected columns from a DbRecord.
    /// `col_indices` is a slice of 0-based source indices (0=score, 1=extra[0], etc.)
    pub fn extract_columns<'a>(&self, record: &'a DbRecord, col_indices: &[usize]) -> Vec<&'a str> {
        col_indices.iter().map(|&idx| {
            if idx == 0 {
                record.score.as_str()
            } else if idx - 1 < record.extra.len() {
                record.extra[idx - 1].as_str()
            } else {
                "."
            }
        }).collect()
    }

    pub fn lookup(&mut self, chrom: &str, pos: u32) -> Vec<DbRecord> {
        let chrom_bare = chrom.trim_start_matches("chr");

        // HashMap: served from OS page cache, no disk seeks — skip block cache
        if self.is_in_memory() {
            return self.lookup_inner(chrom_bare, pos, 0);
        }

        // Block cache for disk-based backends (SelfContained, IndexOnly)
        let bin_size = self.bin_size_hint();
        if bin_size > 0 {
            let bin = (pos / bin_size) * bin_size;
            if let Some(ref c) = self.cache {
                if c.chrom == chrom_bare && c.bin == bin {
                    return c.records.iter()
                        .filter(|r| r.start == pos)
                        .cloned()
                        .collect();
                }
            }
            let records = self.lookup_inner(chrom_bare, pos, bin);
            self.cache = Some(BlockCache {
                chrom:   chrom_bare.to_string(),
                bin,
                records: records.clone(),
            });
            return records.into_iter().filter(|r| r.start == pos).collect();
        }

        self.lookup_inner(chrom_bare, pos, 0)
    }

    fn bin_size_hint(&self) -> u32 {
        match &self.backend {
            IndexBackend::SelfContained(b) | IndexBackend::IndexOnly(b) => b.bin_size(),
            IndexBackend::HashMap { bin_size, .. } => *bin_size,
            IndexBackend::FullScan(_) => 0,
        }
    }

    // lookup_inner returns ALL records in the bin (not filtered by pos).
    // The caller (lookup) filters for exact pos match or stores in cache.
    fn lookup_inner(&self, chrom_bare: &str, pos: u32, bin: u32) -> Vec<DbRecord> {
        match &self.backend {
            // ── Self-contained v2: reads entire bin block from .vnidx ─────────
            IndexBackend::SelfContained(bidx) => {
                let bin_used = if bin > 0 { bin } else {
                    (pos / bidx.bin_size()) * bidx.bin_size()
                };
                bidx.lookup_raw_bin(chrom_bare, bin_used)
                    .into_iter()
                    .filter_map(DbRecord::parse)
                    .collect()
            }
            // ── Index-only v1: binary search → byte range → read .txt mmap ───
            IndexBackend::IndexOnly(bidx) => {
                let mmap = match &self.mmap { Some(m) => m, None => return vec![] };
                let bin_used = if bin > 0 { bin } else {
                    (pos / bidx.bin_size()) * bidx.bin_size()
                };
                if let Some((start, end)) = bidx.get_range(chrom_bare, pos) {
                    let slice = &mmap[start as usize .. end as usize];
                    Self::scan_slice_all(slice)
                } else { vec![] }
            }
            IndexBackend::HashMap { index, bin_size } => {
                let mmap = match &self.mmap { Some(m) => m, None => return vec![] };
                let b = if bin > 0 { bin } else { (pos / bin_size) * bin_size };
                match index.get(&(chrom_bare.to_string(), b)) {
                    Some(r) => {
                        let slice = &mmap[r.start as usize .. r.end as usize];
                        // exact-match scan: only parse records at the target position
                        Self::scan_slice_static(slice, pos)
                    }
                    None => vec![],
                }
            }
            IndexBackend::FullScan(fi) => {
                let mmap = match &self.mmap { Some(m) => m, None => return vec![] };
                let entries = match fi.get(chrom_bare) { Some(e) => e, None => return vec![] };
                let idx = entries.partition_point(|e| e.0 < pos);
                let mut results = Vec::new();
                for &(entry_pos, byte_offset) in &entries[idx..] {
                    if entry_pos != pos { break; }
                    let start = byte_offset as usize;
                    if start >= mmap.len() { continue; }
                    let end = mmap[start..].iter().position(|&b| b==b'\n')
                        .map(|p| start+p).unwrap_or(mmap.len());
                    if let Some(r) = DbRecord::parse(&mmap[start..end]) { results.push(r); }
                }
                results
            }
        }
    }

    /// Parse ALL records from a bin slice (for block cache population).
    fn scan_slice_all(slice: &[u8]) -> Vec<DbRecord> {
        slice.split(|&b| b == b'\n')
            .filter(|l| !l.is_empty() && l[0] != b'#')
            .filter_map(DbRecord::parse)
            .collect()
    }

    fn scan_slice_static(slice: &[u8], target_pos: u32) -> Vec<DbRecord> {
        let mut results = Vec::new();
        for line in slice.split(|&b| b == b'\n') {
            if line.is_empty() || line[0] == b'#' { continue; }
            if let Some(pos) = quick_pos_static(line) {
                if pos == target_pos {
                    if let Some(r) = DbRecord::parse(line) { results.push(r); }
                } else if pos > target_pos { break; }
            }
        }
        results
    }

}

// ── header parser ─────────────────────────────────────────────────────────────

fn parse_headers(mmap: &Mmap) -> Vec<String> {
    // Find the first line starting with '#' that contains tab-separated column names
    for line in mmap.split(|&b| b == b'\n').take(5) {
        if line.starts_with(b"#") {
            if let Ok(s) = std::str::from_utf8(line) {
                let cols: Vec<String> = s
                    .trim_start_matches('#')
                    .split('\t')
                    .map(|c| c.trim().to_string())
                    .collect();
                if cols.len() >= 5 {
                    return cols;
                }
            }
        }
    }
    Vec::new()
}

// ── .idx loader ───────────────────────────────────────────────────────────────

fn load_idx(path: &Path) -> Result<(FxHashMap<(String, u32), BinRange>, u32)> {
    let file = File::open(path)
        .with_context(|| format!("cannot open .idx: {}", path.display()))?;
    let reader = BufReader::new(file);

    let mut bin_size = 1000u32;
    let mut map: FxHashMap<(String, u32), BinRange> = FxHashMap::default();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with("#BIN") {
            if let Some(size_s) = line.split_whitespace().nth(1) {
                bin_size = size_s.parse().unwrap_or(1000);
            }
            continue;
        }
        if line.starts_with('#') || line.trim().is_empty() { continue; }

        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 4 { continue; }

        let chrom      = parts[0].trim_start_matches("chr").to_string();
        let bin_start: u32 = match parts[1].parse() { Ok(v) => v, Err(_) => continue };
        let offset_s: u64  = match parts[2].parse() { Ok(v) => v, Err(_) => continue };
        let offset_e: u64  = match parts[3].parse() { Ok(v) => v, Err(_) => continue };

        map.insert((chrom, bin_start), BinRange { start: offset_s, end: offset_e });
    }

    Ok((map, bin_size))
}

// ── fallback full index ───────────────────────────────────────────────────────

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

fn quick_pos_static(line: &[u8]) -> Option<u32> {
    let mut it = line.splitn(3, |&b| b == b'\t');
    it.next()?;
    std::str::from_utf8(it.next()?).ok()?.trim().parse().ok()
}

fn quick_pos(line: &[u8]) -> Option<u32> {
    let mut fields = line.splitn(3, |&b| b == b'\t');
    fields.next()?;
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
    /// Column 6 (first score/annotation column)
    pub score:  String,
    /// Columns 7+ (all remaining columns)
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
