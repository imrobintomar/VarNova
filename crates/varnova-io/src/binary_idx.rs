//! VarNova Self-Contained Binary Index (.vnidx v2)
//!
//! The .vnidx file contains BOTH the bin index AND the data records.
//! The original .txt file is NOT needed at runtime — only during conversion.
//!
//! Format:
//!   [Header        32 bytes ]
//!   [Chrom table   n×32     ]
//!   [Column names  var len  ]  null-separated, length-prefixed
//!   [Index array   n×25     ]  sorted (chrom_id, bin) → data_offset, data_len
//!   [Data section  var len  ]  raw tab-separated record bytes, per-bin blocks
//!
//! RAM during queries:
//!   Index  : O(log N) × 25 bytes   ≈ 700 bytes per query (binary search)
//!   Data   : ~300–500 bytes per matching record
//!   Total  : < 1 KB per variant lookup vs ~27 KB with .txt mmap

use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write as IoWrite};
use std::path::Path;

use anyhow::{bail, Context, Result};
use memmap2::{Advice, Mmap};

// ── Constants ─────────────────────────────────────────────────────────────────

const MAGIC_V1:    [u8; 4] = *b"VNIX";   // index-only, points into .txt
const MAGIC_V2:    [u8; 4] = *b"VNX2";   // self-contained, data embedded
const VERSION:     u16     = 2;
const HEADER_SIZE: usize   = 64;
const HEADER_V1:   usize   = 32;
const CHROM_ROW:   usize   = 32;
const ENTRY_SIZE:  usize   = 25;  // v2: chrom_id(1)+bin(4)+data_off(8)+data_len(8)+reserved(4)
const ENTRY_V1:    usize   = 21;  // v1: chrom_id(1)+bin(4)+data_off(8)+data_len(8)

// ── Entry ─────────────────────────────────────────────────────────────────────

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Entry {
    pub chrom_id: u8,
    pub bin:      u32,
    pub data_off: u64,
    pub data_len: u64,
}

impl Entry {
    fn from_bytes(b: &[u8; ENTRY_SIZE]) -> Self {
        Self {
            chrom_id: b[0],
            bin:      u32::from_le_bytes(b[1..5].try_into().unwrap()),
            data_off: u64::from_le_bytes(b[5..13].try_into().unwrap()),
            data_len: u64::from_le_bytes(b[13..21].try_into().unwrap()),
        }
    }
    fn to_bytes(&self) -> [u8; ENTRY_SIZE] {
        let mut b = [0u8; ENTRY_SIZE];
        b[0] = self.chrom_id;
        b[1..5].copy_from_slice(&self.bin.to_le_bytes());
        b[5..13].copy_from_slice(&self.data_off.to_le_bytes());
        b[13..21].copy_from_slice(&self.data_len.to_le_bytes());
        b
    }
}

// ── Reader ────────────────────────────────────────────────────────────────────

pub struct BinaryIndex {
    mmap:              Mmap,
    bin_size:          u32,
    n_entries:         u64,
    entry_offset:      usize,
    entry_size:        usize,     // 21 for v1, 25 for v2
    data_section_start: usize,   // byte offset where data section begins (0 for v1)
    pub version:       IdxVersion,
    pub headers:       Vec<String>,
    chrom_ids:         std::collections::HashMap<String, u8>,
}

/// Whether the index is self-contained (v2) or index-only pointing into .txt (v1)
#[derive(Clone, Copy, PartialEq)]
pub enum IdxVersion { V1, V2 }

impl BinaryIndex {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("cannot open .vnidx: {}", path.display()))?;
        let mmap = unsafe { Mmap::map(&file) }?;

        if mmap.len() < 4 {
            bail!("file too small: {}", path.display());
        }

        // detect format by magic bytes
        if &mmap[0..4] == &MAGIC_V1 {
            return Self::open_v1(path, mmap);
        }
        if &mmap[0..4] != &MAGIC_V2 {
            bail!("not a VarNova index (unknown magic): {}", path.display());
        }
        let version   = u16::from_le_bytes(mmap[4..6].try_into().unwrap());
        if version != VERSION {
            bail!("unsupported .vnidx version {version} (need {VERSION})");
        }
        let bin_size    = u32::from_le_bytes(mmap[6..10].try_into().unwrap());
        let n_chroms    = mmap[10] as usize;
        let n_entries   = u64::from_le_bytes(mmap[11..19].try_into().unwrap());
        let col_section = u64::from_le_bytes(mmap[19..27].try_into().unwrap()) as usize;
        let idx_section = u64::from_le_bytes(mmap[27..35].try_into().unwrap()) as usize;

        // parse chrom table
        let chrom_base = HEADER_SIZE;
        let mut chrom_ids = std::collections::HashMap::new();
        for i in 0..n_chroms {
            let row = chrom_base + i * CHROM_ROW;
            let id  = mmap[row];
            let end = mmap[row+1..row+CHROM_ROW]
                .iter().position(|&b| b == 0).unwrap_or(CHROM_ROW-1);
            let name = std::str::from_utf8(&mmap[row+1..row+1+end])
                .unwrap_or("").to_string();
            chrom_ids.insert(name, id);
        }

        // parse column names (null-separated length-prefixed block)
        let headers = if col_section < idx_section {
            parse_col_section(&mmap[col_section..idx_section])
        } else {
            Vec::new()
        };

        let data_section_start = idx_section + n_entries as usize * ENTRY_SIZE;

        // Index section: binary-searched on every lookup — preload into page cache.
        // MADV_RANDOM on the data section was tested and reverted: it eliminates
        // kernel readahead but causes 460× more individual page faults (186M vs 404k),
        // tripling sys-time. The kernel's default readahead is net-positive here.
        let idx_len = data_section_start.saturating_sub(idx_section);
        let _ = mmap.advise_range(Advice::WillNeed, idx_section, idx_len);

        let size_mb = path.metadata()
            .map(|m| m.len() as f64 / 1_048_576.0)
            .unwrap_or(0.0);
        log::info!(
            "  using self-contained .vnidx for {} ({:.0} MB, zero-RAM queries)",
            path.file_name().unwrap_or_default().to_str().unwrap_or(""),
            size_mb
        );

        Ok(Self {
            mmap, bin_size, n_entries,
            entry_offset: idx_section,
            entry_size: ENTRY_SIZE,
            data_section_start,
            version: IdxVersion::V2,
            headers, chrom_ids,
        })
    }

    /// Open a v1 index-only .vnidx (magic VNIX, 21-byte entries, data in .txt).
    fn open_v1(path: &Path, mmap: Mmap) -> Result<Self> {
        if mmap.len() < HEADER_V1 { bail!("v1 .vnidx too small"); }
        let bin_size  = u32::from_le_bytes(mmap[6..10].try_into().unwrap());
        let n_chroms  = mmap[10] as usize;
        let n_entries = u64::from_le_bytes(mmap[11..19].try_into().unwrap());
        let chrom_base = HEADER_V1;
        let mut chrom_ids = std::collections::HashMap::new();
        for i in 0..n_chroms {
            let row = chrom_base + i * CHROM_ROW;
            if row + CHROM_ROW > mmap.len() { break; }
            let id  = mmap[row];
            let end = mmap[row+1..row+CHROM_ROW]
                .iter().position(|&b| b == 0).unwrap_or(CHROM_ROW-1);
            let name = std::str::from_utf8(&mmap[row+1..row+1+end])
                .unwrap_or("").to_string();
            chrom_ids.insert(name, id);
        }
        let entry_offset = HEADER_V1 + n_chroms * CHROM_ROW;
        let size_mb = path.metadata().map(|m| m.len() as f64/1_048_576.0).unwrap_or(0.0);
        log::info!(
            "  using .vnidx v1 (index-only) for {} ({:.1} MB)",
            path.file_name().unwrap_or_default().to_str().unwrap_or(""), size_mb
        );
        Ok(Self {
            mmap, bin_size, n_entries,
            entry_offset,
            entry_size: ENTRY_V1,
            data_section_start: 0,
            version: IdxVersion::V1,
            headers: Vec::new(),
            chrom_ids,
        })
    }

    /// Binary search — works for both v1 (21-byte) and v2 (25-byte) entries.
    fn binary_search(&self, chrom_id: u8, bin: u32) -> Option<Entry> {
        let n    = self.n_entries as usize;
        let base = self.entry_offset;
        let esz  = self.entry_size;
        let mut lo = 0usize; let mut hi = n;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let off = base + mid * esz;
            // read 21 bytes minimum (v1 layout fits in both)
            let e = self.read_entry(off);
            match (e.chrom_id, e.bin).cmp(&(chrom_id, bin)) {
                std::cmp::Ordering::Less    => lo = mid + 1,
                std::cmp::Ordering::Greater => hi = mid,
                std::cmp::Ordering::Equal   => return Some(e),
            }
        }
        None
    }

    fn read_entry(&self, off: usize) -> Entry {
        // both v1 and v2 share the first 21 bytes layout
        let b = &self.mmap[off..off + 21.min(self.mmap.len() - off)];
        if b.len() < 21 { return Entry { chrom_id: 0, bin: 0, data_off: 0, data_len: 0 }; }
        Entry {
            chrom_id: b[0],
            bin:      u32::from_le_bytes(b[1..5].try_into().unwrap()),
            data_off: u64::from_le_bytes(b[5..13].try_into().unwrap()),
            data_len: u64::from_le_bytes(b[13..21].try_into().unwrap()),
        }
    }

    /// Return byte range [start,end) within .txt mmap for index-only .vnidx v1.
    pub fn get_range(&self, chrom: &str, pos: u32) -> Option<(u64, u64)> {
        let id = self.chrom_ids.get(chrom)?;
        let bin = (pos / self.bin_size) * self.bin_size;
        let n   = self.n_entries as usize;
        let base = self.entry_offset;
        let esz  = self.entry_size;
        let mut lo = 0usize; let mut hi = n;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let off = base + mid * esz;
            let e = self.read_entry(off);
            match (e.chrom_id, e.bin).cmp(&(*id, bin)) {
                std::cmp::Ordering::Less    => lo = mid + 1,
                std::cmp::Ordering::Greater => hi = mid,
                std::cmp::Ordering::Equal   => return Some((e.data_off, e.data_len)),
            }
        }
        None
    }

    pub fn bin_size(&self) -> u32 { self.bin_size }

    /// Return ALL raw record lines for an entire bin (for block cache).
    pub fn lookup_raw_bin(&self, chrom: &str, bin: u32) -> Vec<&[u8]> {
        let chrom_owned = varnova_core::types::normalize_chrom(chrom);
        let chrom_bare = chrom_owned.as_str();
        let id = match self.chrom_ids.get(chrom_bare)
            .or_else(|| self.chrom_ids.get(chrom)) {
            Some(id) => *id,
            None => return vec![],
        };
        if let Some(e) = self.binary_search(id, bin) {
            let ds = e.data_off as usize;
            let de = ds + e.data_len as usize;
            if de <= self.mmap.len() {
                return self.mmap[ds..de].split(|&b| b == b'\n')
                    .filter(|l| !l.is_empty() && l[0] != b'#')
                    .collect();
            }
        }
        vec![]
    }

    /// Return all raw record lines for (chrom, pos) — v2 self-contained only.
    pub fn lookup_raw(&self, chrom: &str, pos: u32) -> Vec<&[u8]> {
        let chrom_owned = varnova_core::types::normalize_chrom(chrom);
        let chrom_bare = chrom_owned.as_str();
        let id = match self.chrom_ids.get(chrom_bare)
            .or_else(|| self.chrom_ids.get(chrom)) {
            Some(id) => *id,
            None     => return vec![],
        };
        let bin = (pos / self.bin_size) * self.bin_size;
        if let Some(e) = self.binary_search(id, bin) {
            let ds = e.data_off as usize;
            let de = ds + e.data_len as usize;
            if de <= self.mmap.len() {
                return scan_block(&self.mmap[ds..de], pos);
            }
        }
        vec![]
    }

    /// Tell the kernel not to readahead the data section.
    /// Call once after open() when input is small (< ~1M variants).
    /// On small inputs the default readahead cascades the entire DB into page
    /// cache (50 GB for 89K variants) even though only a few hundred MB of data
    /// pages are actually needed. MADV_RANDOM disables readahead so only the
    /// accessed pages are loaded — RAM drops to ~3–4 GB with no speed penalty
    /// because the fault count is small (≈360K for 89K variants vs 186M for 28M).
    pub fn hint_random_access(&self) {
        if self.version != IdxVersion::V2 { return; }
        let data_len = self.mmap.len().saturating_sub(self.data_section_start);
        if data_len == 0 { return; }
        let _ = self.mmap.advise_range(Advice::Random, self.data_section_start, data_len);
    }

    /// Release the physical pages for a finished chromosome back to the OS.
    /// Safe for file-backed mmap: kernel re-reads from disk if needed,
    /// but we process chromosomes in order so these pages are never touched again.
    /// Typical saving: ~1/25 of total DB size per chromosome evicted.
    pub fn evict_chrom(&self, chrom: &str) {
        if self.version != IdxVersion::V2 { return; }
        let chrom_owned = varnova_core::types::normalize_chrom(chrom);
        let id = match self.chrom_ids.get(chrom_owned.as_str())
            .or_else(|| self.chrom_ids.get(chrom)) {
            Some(id) => *id,
            None => return,
        };

        let n    = self.n_entries as usize;
        let base = self.entry_offset;
        let esz  = self.entry_size;

        // Binary search: first entry with chrom_id == id
        let mut lo = 0usize; let mut hi = n;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let e = self.read_entry(base + mid * esz);
            if e.chrom_id < id { lo = mid + 1; } else { hi = mid; }
        }
        let first = lo;
        if first >= n { return; }
        if self.read_entry(base + first * esz).chrom_id != id { return; }

        // Binary search: first entry with chrom_id > id (exclusive upper bound)
        let mut lo = first; let mut hi = n;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let e = self.read_entry(base + mid * esz);
            if e.chrom_id <= id { lo = mid + 1; } else { hi = mid; }
        }
        let last_excl = lo;
        if last_excl <= first { return; }

        let first_e = self.read_entry(base + first * esz);
        let last_e  = self.read_entry(base + (last_excl - 1) * esz);
        let data_start = first_e.data_off as usize;
        let data_end   = last_e.data_off as usize + last_e.data_len as usize;
        if data_end <= data_start || data_end > self.mmap.len() { return; }

        let _ = unsafe {
            self.mmap.unchecked_advise_range(
                memmap2::UncheckedAdvice::DontNeed,
                data_start,
                data_end - data_start,
            )
        };
    }

    pub fn resolve_columns(&self, spec: &str) -> Vec<(String, usize)> {
        spec.split(',')
            .filter(|s| !s.trim().is_empty())
            .filter_map(|part| {
                let part = part.trim();
                if let Ok(n) = part.parse::<usize>() {
                    if n >= 6 { return Some((part.to_string(), n - 6)); }
                    return None;
                }
                if let Some(pos) = self.headers.iter().position(|h| {
                    h.trim_start_matches('#').eq_ignore_ascii_case(part)
                }) {
                    if pos >= 5 { return Some((part.to_string(), pos - 5)); }
                }
                None
            })
            .collect()
    }
}

// ── scan a data block for records matching pos ────────────────────────────────

fn scan_block(block: &[u8], target_pos: u32) -> Vec<&[u8]> {
    let mut out = Vec::new();
    for line in block.split(|&b| b == b'\n') {
        if line.is_empty() || line[0] == b'#' { continue; }
        if let Some(pos) = quick_pos(line) {
            if pos == target_pos {
                out.push(line);
            } else if pos > target_pos {
                break;
            }
        }
    }
    out
}

fn quick_pos(line: &[u8]) -> Option<u32> {
    let mut it = line.splitn(3, |&b| b == b'\t');
    it.next()?;
    std::str::from_utf8(it.next()?).ok()?.trim().parse().ok()
}

fn parse_col_section(data: &[u8]) -> Vec<String> {
    if data.len() < 2 { return vec![]; }
    let n = u16::from_le_bytes(data[0..2].try_into().unwrap()) as usize;
    let mut pos = 2usize;
    let mut cols = Vec::with_capacity(n);
    for _ in 0..n {
        if pos >= data.len() { break; }
        let len = data[pos] as usize;
        pos += 1;
        if pos + len > data.len() { break; }
        cols.push(String::from_utf8_lossy(&data[pos..pos+len]).to_string());
        pos += len;
    }
    cols
}

// ── Builder ───────────────────────────────────────────────────────────────────

/// Convert a plain ANNOVAR .txt DB + its .idx into a self-contained .vnidx.
///
/// The .txt file is only needed during this conversion step.
/// At runtime VarNova reads only the .vnidx — the .txt is never touched.
pub fn build_from_txt(txt_path: &Path, idx_path: &Path, out_path: &Path) -> Result<()> {
    // ── 1. read .idx to get bin_size and bin ranges ───────────────────────────
    let mut annovar_bin_size = 1000u32;
    let mut bin_size         = 1000u32;
    // (chrom, annovar_bin) → (file_offset_start, file_offset_end)
    let mut bin_ranges: Vec<(String, u32, u64, u64)> = Vec::new();

    {
        let f = File::open(idx_path)
            .with_context(|| format!("cannot open .idx: {}", idx_path.display()))?;
        for line in BufReader::new(f).lines() {
            let line = line?;
            if line.starts_with("#BIN") {
                if let Some(s) = line.split_whitespace().nth(1) {
                    let raw: u32 = s.parse().unwrap_or(1000);
                    annovar_bin_size = raw;
                    // Floor bin_size so dense DBs (avsnp151 bin=100, 28M entries)
                    // don't produce an index larger than the L3 cache.
                    bin_size = raw.max(10_000);
                    if bin_size != raw {
                        log::info!(
                            "bin_size adjusted {} → {} (dense DB optimisation: \
                             original would produce {}M index entries)",
                            raw, bin_size,
                            (3_000_000_000u64 / raw as u64) / 1_000_000
                        );
                    }
                }
                continue;
            }
            if line.starts_with('#') || line.trim().is_empty() { continue; }
            let p: Vec<&str> = line.split('\t').collect();
            if p.len() < 4 { continue; }
            let chrom = varnova_core::types::normalize_chrom(p[0]);
            let bin:   u32 = match p[1].parse() { Ok(v) => v, Err(_) => continue };
            let start: u64 = match p[2].parse() { Ok(v) => v, Err(_) => continue };
            let end:   u64 = match p[3].parse() { Ok(v) => v, Err(_) => continue };
            bin_ranges.push((chrom, bin, start, end));
        }
    }
    bin_ranges.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));

    // ── Merge many fine-grained ANNOVAR bins into coarser VarNova bins ────────
    // When bin_size > annovar_bin_size (e.g. avsnp151: 10,000 vs 100), each
    // VarNova bin covers `ratio` ANNOVAR bins.  We merge their file byte ranges
    // so the index has entries × (1/ratio) the original count, fitting in L3.
    if bin_size > annovar_bin_size && annovar_bin_size > 0 {
        let ratio = bin_size / annovar_bin_size;
        let mut merged: Vec<(String, u32, u64, u64)> = Vec::with_capacity(
            bin_ranges.len() / ratio as usize + 1
        );
        for (chrom, annovar_pos, file_start, file_end) in bin_ranges {
            // annovar_pos is a genomic position rounded to annovar_bin_size.
            // Round down to the VarNova bin boundary so consecutive ANNOVAR bins
            // that fall in the same VarNova bin get merged into one index entry.
            let varnova_bin = (annovar_pos / bin_size) * bin_size;
            if let Some(last) = merged.last_mut() {
                if last.0 == chrom && last.1 == varnova_bin {
                    // extend existing merged entry's file byte range
                    last.3 = last.3.max(file_end);
                    continue;
                }
            }
            merged.push((chrom, varnova_bin, file_start, file_end));
        }
        log::info!(
            "merged ANNOVAR bins (size={}) → {} VarNova bins (size={})",
            annovar_bin_size, merged.len(), bin_size
        );
        bin_ranges = merged;
    }

    // ── 2. read column headers from .txt ─────────────────────────────────────
    let headers = {
        let f = File::open(txt_path)?;
        let mut line = String::new();
        let mut br = BufReader::new(f);
        for _ in 0..5 {
            line.clear();
            br.read_line(&mut line)?;
            if line.starts_with('#') { break; }
        }
        if line.starts_with('#') {
            line.trim_start_matches('#').split('\t')
                .map(|s| s.trim().to_string()).collect::<Vec<_>>()
        } else { Vec::new() }
    };

    // ── 3. build chrom → id mapping ───────────────────────────────────────────
    let mut chrom_names: Vec<String> = bin_ranges.iter()
        .map(|(c, ..)| c.clone())
        .collect::<std::collections::HashSet<_>>()
        .into_iter()
        .collect();
    chrom_names.sort_by(|a, b| {
        a.parse::<u32>().unwrap_or(u32::MAX)
            .cmp(&b.parse::<u32>().unwrap_or(u32::MAX))
            .then(a.cmp(b))
    });
    if chrom_names.len() > 128 {
        bail!("too many chromosomes: {}", chrom_names.len());
    }
    let chrom_to_id: std::collections::HashMap<&str, u8> = chrom_names.iter()
        .enumerate()
        .map(|(i, c)| (c.as_str(), i as u8))
        .collect();

    // ── 4. open .txt for reading, open output for writing ─────────────────────
    let mut txt = std::io::BufReader::new(
        File::open(txt_path)
            .with_context(|| format!("cannot open .txt: {}", txt_path.display()))?
    );
    let mut out = std::io::BufWriter::new(
        File::create(out_path)
            .with_context(|| format!("cannot create .vnidx: {}", out_path.display()))?
    );

    // placeholder header (we'll overwrite it at the end with correct offsets)
    out.write_all(&[0u8; HEADER_SIZE])?;

    // chrom table
    let chrom_table_offset = HEADER_SIZE;
    for name in &chrom_names {
        let mut row = [0u8; CHROM_ROW];
        row[0] = chrom_to_id[name.as_str()];
        let nb = name.as_bytes();
        let cl = nb.len().min(CHROM_ROW - 1);
        row[1..1+cl].copy_from_slice(&nb[..cl]);
        out.write_all(&row)?;
    }

    // column names section
    let col_section_offset = chrom_table_offset + chrom_names.len() * CHROM_ROW;
    write_col_section(&mut out, &headers)?;

    // placeholder index array (we'll fill data offsets as we write data)
    let n_entries  = bin_ranges.len() as u64;
    let idx_section_offset = {
        // current position after col section — we don't know col section size yet
        // so write col section first, then record position
        let pos = out.stream_position()?;
        pos as usize
    };
    // reserve index array space
    let idx_placeholder = vec![0u8; (n_entries as usize) * ENTRY_SIZE];
    out.write_all(&idx_placeholder)?;

    // ── 5. write data blocks, record offsets ──────────────────────────────────
    let mut entries: Vec<Entry> = Vec::with_capacity(n_entries as usize);
    let mut data_section_start = out.stream_position()? as u64;

    for (chrom, bin, file_start, file_end) in &bin_ranges {
        let chrom_id = match chrom_to_id.get(chrom.as_str()) {
            Some(&id) => id,
            None => continue,
        };

        // seek to this bin's region in the .txt file and copy its bytes
        txt.seek(SeekFrom::Start(*file_start))?;
        let block_len = (file_end - file_start) as usize;
        let mut block = vec![0u8; block_len];
        txt.read_exact(&mut block)?;

        let data_off = out.stream_position()?;
        out.write_all(&block)?;
        let data_end = out.stream_position()?;

        entries.push(Entry {
            chrom_id,
            bin:      *bin,
            data_off,
            data_len: data_end - data_off,
        });
    }

    // sort entries for binary search
    entries.sort_unstable();

    // ── 6. write index array at its reserved position ─────────────────────────
    out.seek(SeekFrom::Start(idx_section_offset as u64))?;
    for entry in &entries {
        out.write_all(&entry.to_bytes())?;
    }

    // ── 7. write header with correct offsets ──────────────────────────────────
    out.seek(SeekFrom::Start(0))?;
    let n_chroms = chrom_names.len() as u8;
    let mut hdr = [0u8; HEADER_SIZE];
    hdr[0..4].copy_from_slice(&MAGIC_V2);
    hdr[4..6].copy_from_slice(&VERSION.to_le_bytes());
    hdr[6..10].copy_from_slice(&bin_size.to_le_bytes());
    hdr[10] = n_chroms;
    hdr[11..19].copy_from_slice(&n_entries.to_le_bytes());
    hdr[19..27].copy_from_slice(&(col_section_offset as u64).to_le_bytes());
    hdr[27..35].copy_from_slice(&(idx_section_offset as u64).to_le_bytes());
    hdr[35..43].copy_from_slice(&data_section_start.to_le_bytes());
    out.write_all(&hdr)?;

    log::info!(
        "built self-contained .vnidx: {} bins, {} chroms, bin_size={}",
        n_entries, n_chroms, bin_size
    );
    Ok(())
}

fn write_col_section(out: &mut impl IoWrite, cols: &[String]) -> Result<()> {
    let n = cols.len().min(u16::MAX as usize) as u16;
    out.write_all(&n.to_le_bytes())?;
    for col in cols.iter().take(n as usize) {
        let b = col.as_bytes();
        let l = b.len().min(255) as u8;
        out.write_all(&[l])?;
        out.write_all(&b[..l as usize])?;
    }
    Ok(())
}

// ── Legacy: build index-only .vnidx from ANNOVAR .idx (no embedded data) ─────
// Used for databases where you only want fast bin lookup into the .txt file.

pub fn build_from_annovar_idx(idx_path: &Path, out_path: &Path) -> Result<()> {
    // Re-export the v1 format builder for backward compatibility
    // (used when .txt is too large to copy but .idx is available)
    build_v1_from_idx(idx_path, out_path)
}

fn build_v1_from_idx(idx_path: &Path, out_path: &Path) -> Result<()> {
    use std::collections::HashSet;

    const MAGIC_V1: [u8; 4] = *b"VNIX";
    const HEADER_V1: usize  = 32;
    const ENTRY_V1:  usize  = 21;

    let f = File::open(idx_path)?;
    let reader = BufReader::new(f);
    let mut bin_size = 1000u32;
    let mut raw: Vec<(String, u32, u64, u64)> = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with("#BIN") {
            if let Some(s) = line.split_whitespace().nth(1) {
                bin_size = s.parse().unwrap_or(1000);
            }
            continue;
        }
        if line.starts_with('#') || line.trim().is_empty() { continue; }
        let p: Vec<&str> = line.split('\t').collect();
        if p.len() < 4 { continue; }
        let chrom = varnova_core::types::normalize_chrom(p[0]);
        let bin:   u32 = match p[1].parse() { Ok(v) => v, Err(_) => continue };
        let start: u64 = match p[2].parse() { Ok(v) => v, Err(_) => continue };
        let end:   u64 = match p[3].parse() { Ok(v) => v, Err(_) => continue };
        raw.push((chrom, bin, start, end));
    }

    let mut names: Vec<String> = raw.iter().map(|(c,..)| c.clone())
        .collect::<HashSet<_>>().into_iter().collect();
    names.sort_by(|a,b|
        a.parse::<u32>().unwrap_or(u32::MAX)
            .cmp(&b.parse::<u32>().unwrap_or(u32::MAX)).then(a.cmp(b)));
    if names.len() > 128 { bail!("too many chroms"); }
    let to_id: std::collections::HashMap<&str,u8> = names.iter().enumerate()
        .map(|(i,c)| (c.as_str(), i as u8)).collect();

    #[derive(PartialEq,Eq,PartialOrd,Ord)]
    struct E { cid:u8, bin:u32, s:u64, e:u64 }
    let mut entries: Vec<E> = raw.iter().filter_map(|(c,b,s,e)| {
        Some(E { cid: *to_id.get(c.as_str())?, bin:*b, s:*s, e:*e })
    }).collect();
    entries.sort_unstable();

    let mut out = std::io::BufWriter::new(File::create(out_path)?);
    let n_chroms  = names.len() as u8;
    let n_entries = entries.len() as u64;

    let mut hdr = [0u8; HEADER_V1];
    hdr[0..4].copy_from_slice(&MAGIC_V1);
    hdr[4..6].copy_from_slice(&(1u16).to_le_bytes());
    hdr[6..10].copy_from_slice(&bin_size.to_le_bytes());
    hdr[10] = n_chroms;
    hdr[11..19].copy_from_slice(&n_entries.to_le_bytes());
    out.write_all(&hdr)?;

    for name in &names {
        let mut row = [0u8; 32usize];
        row[0] = to_id[name.as_str()];
        let nb = name.as_bytes(); let cl = nb.len().min(31);
        row[1..1+cl].copy_from_slice(&nb[..cl]);
        out.write_all(&row)?;
    }
    for e in &entries {
        let mut b = [0u8; ENTRY_V1];
        b[0] = e.cid;
        b[1..5].copy_from_slice(&e.bin.to_le_bytes());
        b[5..13].copy_from_slice(&e.s.to_le_bytes());
        b[13..21].copy_from_slice(&e.e.to_le_bytes());
        out.write_all(&b)?;
    }
    Ok(())
}
