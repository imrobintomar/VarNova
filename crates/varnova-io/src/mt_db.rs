//! Positional lookup table for mitochondrial annotation databases.
//!
//! The entire MT genome is only ~16,569 bp, so a HashMap<(pos, ref, alt), values>
//! is far simpler and faster than an interval tree or binary-search index.
//!
//! Shared by: gnomAD-MT, MITOMAP, MitoTip, PON-mt-tRNA.
//!
//! File format (tab-separated, plain text):
//!   #Pos  Ref  Alt  Col1  Col2  ...
//!   1234  A    G    0.001  0.95
//!
//! Column 0: rCRS 1-based position
//! Column 1: Ref allele (or "." for any-allele / site-level entries)
//! Column 2: Alt allele (or "." for any-allele / site-level entries)
//! Column 3+: database-specific values (named in header)

use std::collections::HashMap;
use std::path::Path;
use anyhow::Result;

type AlleleMap = HashMap<(String, String), Vec<String>>;

pub struct MtDb {
    pub name:    String,
    pub headers: Vec<String>, // names of columns 3+ from the file header
    // pos → (ref_al.to_uppercase(), alt_al.to_uppercase()) → values
    records: HashMap<u32, AlleleMap>,
}

impl MtDb {
    pub fn load(path: &Path, name: &str) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| anyhow::anyhow!("cannot read MT DB {}: {e}", path.display()))?;

        let mut iter = text.lines().peekable();

        // Skip ## meta-comment lines; first # line is the header
        while iter.peek().map(|l| l.starts_with("##")).unwrap_or(false) {
            iter.next();
        }

        let header = iter.next().unwrap_or("");
        let headers: Vec<String> = if header.starts_with('#') {
            header.trim_start_matches('#')
                  .split('\t')
                  .skip(3)
                  .map(str::to_string)
                  .collect()
        } else {
            vec![]
        };

        let mut records: HashMap<u32, AlleleMap> = HashMap::new();

        for line in iter {
            if line.is_empty() || line.starts_with('#') { continue; }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() < 3 { continue; }

            let pos: u32 = match cols[0].parse() { Ok(v) => v, Err(_) => continue };
            let ref_al = cols[1].to_uppercase();
            let alt_al = cols[2].to_uppercase();
            let values: Vec<String> = cols[3..].iter().map(|s| s.to_string()).collect();

            records.entry(pos)
                   .or_default()
                   .insert((ref_al, alt_al), values);
        }

        let n_pos = records.len();
        let n_var: usize = records.values().map(|m| m.len()).sum();
        log::info!("MT DB '{}': {n_var} variants at {n_pos} positions from {}", name, path.display());

        Ok(Self { name: name.to_string(), headers, records })
    }

    /// Look up values for a specific (pos, ref, alt).
    ///
    /// Resolution order:
    ///   1. Exact (ref, alt) match
    ///   2. Any-allele wildcard (".", ".") — used by site-level MITOMAP entries
    pub fn lookup(&self, pos: u32, ref_al: &str, alt_al: &str) -> Option<&Vec<String>> {
        let allele_map = self.records.get(&pos)?;
        let key = (ref_al.to_uppercase(), alt_al.to_uppercase());
        allele_map.get(&key)
            .or_else(|| allele_map.get(&(".".to_string(), ".".to_string())))
    }

    /// Return the value at column `col` (0-indexed, relative to col 3 in the file)
    /// for the given variant. Returns `"."` if the variant is not found or the column
    /// is missing/empty.
    pub fn get(&self, pos: u32, ref_al: &str, alt_al: &str, col: usize) -> &str {
        self.lookup(pos, ref_al, alt_al)
            .and_then(|v| v.get(col))
            .map(|s| s.as_str())
            .filter(|s| !s.is_empty() && *s != "NA" && *s != "N/A")
            .unwrap_or(".")
    }

    pub fn len(&self) -> usize {
        self.records.values().map(|m| m.len()).sum()
    }
    pub fn is_empty(&self) -> bool { self.records.is_empty() }
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn write_temp(s: &str) -> tempfile::NamedTempFile {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        f.write_all(s.as_bytes()).unwrap();
        f
    }

    const SAMPLE: &str = "\
#Pos\tRef\tAlt\tAF\tmax_HL\n\
1234\tA\tG\t0.001\t0.95\n\
1234\tA\tC\t0.0005\t0.80\n\
5678\t.\t.\t0.0001\t.\n\
";

    #[test]
    fn test_exact_lookup() {
        let f = write_temp(SAMPLE);
        let db = MtDb::load(f.path(), "test").unwrap();
        assert_eq!(db.get(1234, "A", "G", 0), "0.001");
        assert_eq!(db.get(1234, "A", "G", 1), "0.95");
        assert_eq!(db.get(1234, "A", "C", 0), "0.0005");
    }

    #[test]
    fn test_wildcard_fallback() {
        let f = write_temp(SAMPLE);
        let db = MtDb::load(f.path(), "test").unwrap();
        // pos 5678 has (".", ".") key — should match any allele
        assert_eq!(db.get(5678, "T", "C", 0), "0.0001");
        assert_eq!(db.get(5678, "G", "A", 0), "0.0001");
    }

    #[test]
    fn test_missing_variant() {
        let f = write_temp(SAMPLE);
        let db = MtDb::load(f.path(), "test").unwrap();
        assert_eq!(db.get(9999, "A", "G", 0), ".");
        assert_eq!(db.get(1234, "A", "T", 0), "."); // wrong alt
    }

    #[test]
    fn test_case_insensitive() {
        let f = write_temp(SAMPLE);
        let db = MtDb::load(f.path(), "test").unwrap();
        assert_eq!(db.get(1234, "a", "g", 0), "0.001"); // lowercase input
    }
}
