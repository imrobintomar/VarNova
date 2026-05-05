use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use anyhow::{bail, Context, Result};

/// An indexed FASTA reader (requires .fai index).
/// Used for retrieving mRNA and reference sequences.
pub struct IndexedFasta {
    file: File,
    index: HashMap<String, FaiEntry>,
}

#[derive(Debug)]
struct FaiEntry {
    length:     u64, // sequence length in bases
    offset:     u64, // byte offset of first base
    line_bases: u64, // bases per line
    line_bytes: u64, // bytes per line (includes newline)
}

impl IndexedFasta {
    /// Open a FASTA and its .fai index (path + ".fai")
    pub fn open(fasta_path: &Path) -> Result<Self> {
        let fai_path = fasta_path.with_extension(
            format!("{}.fai", fasta_path.extension().unwrap_or_default().to_str().unwrap_or(""))
        );
        // try path.fai or path + ".fai"
        let fai_path = if fai_path.exists() {
            fai_path
        } else {
            let mut p = fasta_path.to_path_buf();
            let name = p.file_name().unwrap().to_str().unwrap().to_string();
            p.set_file_name(format!("{name}.fai"));
            p
        };

        let file = File::open(fasta_path)
            .with_context(|| format!("cannot open FASTA: {}", fasta_path.display()))?;
        let fai_file = File::open(&fai_path)
            .with_context(|| format!("cannot open .fai index: {}", fai_path.display()))?;

        let mut index = HashMap::new();
        for line in BufReader::new(fai_file).lines() {
            let line = line?;
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() < 5 {
                continue;
            }
            let name       = parts[0].to_string();
            let length     = parts[1].parse::<u64>()?;
            let offset     = parts[2].parse::<u64>()?;
            let line_bases = parts[3].parse::<u64>()?;
            let line_bytes = parts[4].parse::<u64>()?;
            index.insert(name, FaiEntry { length, offset, line_bases, line_bytes });
        }

        Ok(Self { file, index })
    }

    /// Fetch sequence for `name` in range [start, end] (1-based inclusive).
    pub fn fetch(&mut self, name: &str, start: u32, end: u32) -> Result<Vec<u8>> {
        let entry = self.index.get(name)
            .with_context(|| format!("sequence '{name}' not in FASTA index"))?;

        let start0 = (start as u64).saturating_sub(1); // to 0-based
        let end0   = end as u64;
        let length = end0 - start0;

        if end0 > entry.length {
            bail!("requested range [{start}, {end}] exceeds sequence length {}", entry.length);
        }

        // calculate byte offset in file
        let full_lines  = start0 / entry.line_bases;
        let line_offset = start0 % entry.line_bases;
        let byte_offset = entry.offset
            + full_lines * entry.line_bytes
            + line_offset;

        self.file.seek(SeekFrom::Start(byte_offset))?;

        let mut result = Vec::with_capacity(length as usize);
        let mut remaining = length;

        let mut buf = [0u8; 4096];
        while remaining > 0 {
            let n = self.file.read(&mut buf)?;
            if n == 0 {
                bail!("unexpected EOF reading FASTA");
            }
            for &b in &buf[..n] {
                if remaining == 0 {
                    break;
                }
                if b != b'\n' && b != b'\r' {
                    result.push(b.to_ascii_uppercase());
                    remaining -= 1;
                }
            }
        }

        Ok(result)
    }

    pub fn sequence_names(&self) -> impl Iterator<Item = &str> {
        self.index.keys().map(String::as_str)
    }

    pub fn sequence_length(&self, name: &str) -> Option<u64> {
        self.index.get(name).map(|e| e.length)
    }
}
