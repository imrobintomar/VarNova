use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result};
use noodles_bgzf as bgzf;
use noodles_core::Region;
use noodles_tabix as tabix;

use crate::db::DbRecord;

/// Tabix-based DB lookup — replaces HashMap index with a tiny .tbi sidecar.
///
/// RAM: ~1-3 MB per database (just the .tbi index).
/// Any size database file (1 GB or 100 GB) uses the same tiny footprint.
/// The OS pages in only the 64 KB BGZF blocks actually queried.
pub struct TabixLookup {
    path:    std::path::PathBuf,
    index:   tabix::Index,
    pub headers: Vec<String>,
}

impl TabixLookup {
    /// Open a bgzip-compressed + tabix-indexed file.
    /// Expects `path.tbi` sidecar to exist.
    pub fn open(path: &Path) -> Result<Self> {
        let tbi_path = {
            let mut p = path.to_path_buf();
            let name = p.file_name().unwrap().to_str().unwrap().to_string();
            p.set_file_name(format!("{name}.tbi"));
            p
        };

        let index = tabix::read(&tbi_path)
            .with_context(|| format!("cannot read tabix index: {}", tbi_path.display()))?;

        // read column headers from first few lines of bgzf file
        let headers = read_bgzf_headers(path)?;

        let tbi_size_mb = tbi_path.metadata()
            .map(|m| m.len() as f64 / 1_048_576.0)
            .unwrap_or(0.0);

        log::info!(
            "  using tabix for {} ({:.1} MB index)",
            path.file_name().unwrap_or_default().to_str().unwrap_or(""),
            tbi_size_mb
        );

        Ok(Self { path: path.to_path_buf(), index, headers })
    }

    /// Look up all records at (chrom, pos) using tabix random access.
    pub fn lookup(&self, chrom: &str, pos: u32) -> Vec<DbRecord> {
        // try both chr-prefixed and bare chromosome names
        let chrom_bare = chrom.trim_start_matches("chr");
        let chrom_chr  = format!("chr{chrom_bare}");

        self.lookup_region(&chrom_chr, pos)
            .or_else(|_| self.lookup_region(chrom_bare, pos))
            .unwrap_or_default()
    }

    fn lookup_region(&self, chrom: &str, pos: u32) -> Result<Vec<DbRecord>> {
        let region: Region = format!("{chrom}:{pos}-{pos}")
            .parse()
            .with_context(|| format!("invalid region {chrom}:{pos}"))?;

        let file = File::open(&self.path)
            .with_context(|| format!("cannot open bgzf: {}", self.path.display()))?;
        let mut reader = bgzf::Reader::new(file);

        let chunks = self.index.query(&region)
            .with_context(|| format!("tabix query failed for {chrom}:{pos}"))?;

        let mut results = Vec::new();

        for chunk in chunks {
            reader.seek_to_virtual_position(chunk.start())
                .with_context(|| "bgzf seek failed")?;

            let buf_reader = BufReader::new(&mut reader);
            let end_vpos = chunk.end();

            for line in buf_reader.lines() {
                let line = line?;

                // stop when we've passed the chunk end
                // (approximate — we check position match below)
                if line.is_empty() || line.starts_with('#') {
                    continue;
                }

                if let Some(record) = DbRecord::parse(line.as_bytes()) {
                    if record.start == pos {
                        results.push(record);
                    } else if record.start > pos {
                        break; // sorted — no more matches in this chunk
                    }
                }

                let _ = end_vpos; // position check handled by tabix chunks
            }
        }

        Ok(results)
    }

    /// Resolve column spec (names or 1-based numbers) to 0-based source indices.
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

/// Read column headers from the first `#` line of a bgzf file.
fn read_bgzf_headers(path: &Path) -> Result<Vec<String>> {
    let file = File::open(path)?;
    let mut reader = bgzf::Reader::new(file);
    let buf = BufReader::new(&mut reader);

    for line in buf.lines().take(10) {
        let line = line?;
        if line.starts_with('#') {
            let cols: Vec<String> = line
                .trim_start_matches('#')
                .split('\t')
                .map(|s| s.trim().to_string())
                .collect();
            if cols.len() >= 5 {
                return Ok(cols);
            }
        } else {
            break; // no header found
        }
    }
    Ok(Vec::new())
}
