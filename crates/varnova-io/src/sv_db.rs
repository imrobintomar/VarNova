//! SV population database — interval-tree overlap lookup.
//!
//! File format (tab-separated with header):
//!   #Chr  Start  End  SvType  AF  ID  [extra columns...]
//!   1     100000 200000  DEL   0.01  gnomAD4_DEL_1  0.05
//!
//! All SV databases (gnomAD-SV, DGV, dbVar) use this same schema.
//! Prepare scripts in scripts/prepare_gnomad_sv.py / prepare_dgv.py.

use std::collections::HashMap;
use std::path::Path;
use anyhow::Result;
use rust_lapper::{Interval, Lapper};

type Iv = Interval<u32, usize>; // value = index into records Vec

// ── Record ────────────────────────────────────────────────────────────────────

pub struct SvRecord {
    pub start:   u32,
    pub end:     u32,
    pub sv_type: String,
    pub af:      String,
    pub id:      String,
    pub extra:   Vec<String>, // columns beyond col 5
}

// ── SvDb ─────────────────────────────────────────────────────────────────────

pub struct SvDb {
    pub name:    String,           // logical name: "gnomad_sv" / "dgv" / etc.
    pub headers: Vec<String>,      // extra column names from file header
    records:     Vec<SvRecord>,
    chroms:      HashMap<String, Lapper<u32, usize>>,
}

impl SvDb {
    /// Load a VarNova SV database TSV.
    ///
    /// `name` is a free label used by the annotation engine to route hits
    /// to the correct output columns ("gnomad_sv", "dgv").
    pub fn load(path: &Path, name: &str) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| anyhow::anyhow!("cannot read SV DB {}: {e}", path.display()))?;

        let mut iter = text.lines().peekable();

        // Skip double-hash meta-comment lines, keep first single-hash header
        let mut header_line: Option<&str> = None;
        while let Some(&line) = iter.peek() {
            if line.starts_with("##") {
                iter.next();
            } else if line.starts_with('#') {
                header_line = Some(line);
                iter.next();
                break;
            } else {
                break;
            }
        }

        let extra_headers: Vec<String> = header_line
            .map(|h| h.trim_start_matches('#').split('\t').skip(6)
                      .map(str::to_string).collect())
            .unwrap_or_default();

        let mut records: Vec<SvRecord> = Vec::new();
        let mut chrom_ivs: HashMap<String, Vec<Iv>> = HashMap::new();

        for line in iter {
            if line.is_empty() || line.starts_with('#') { continue; }
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() < 3 { continue; }

            let chrom = cols[0].trim_start_matches("chr").to_string();
            let start: u32 = match cols.get(1).and_then(|s| s.parse().ok()) {
                Some(v) => v, None => continue,
            };
            let end: u32 = match cols.get(2).and_then(|s| s.parse().ok()) {
                Some(v) => v, None => continue,
            };
            if end < start { continue; }

            let idx = records.len();
            records.push(SvRecord {
                start,
                end,
                sv_type: cols.get(3).copied().unwrap_or(".").to_string(),
                af:      cols.get(4).copied().unwrap_or(".").to_string(),
                id:      cols.get(5).copied().unwrap_or(".").to_string(),
                extra:   cols.get(6..).map(|s| s.iter().map(|v| v.to_string()).collect())
                             .unwrap_or_default(),
            });

            // Lapper uses 0-based half-open [start, stop)
            chrom_ivs.entry(chrom).or_default()
                .push(Iv { start: start.saturating_sub(1), stop: end, val: idx });
        }

        let chroms: HashMap<String, Lapper<u32, usize>> = chrom_ivs
            .into_iter()
            .map(|(c, mut ivs)| {
                ivs.sort_by_key(|iv| iv.start);
                (c, Lapper::new(ivs))
            })
            .collect();

        log::info!("SV DB '{}': {} records from {}", name, records.len(), path.display());
        Ok(Self { name: name.to_string(), headers: extra_headers, records, chroms })
    }

    /// Return all records overlapping [start, end] (1-based, inclusive) with
    /// reciprocal overlap ≥ `min_reciprocal` and matching `sv_type_filter` (if given).
    ///
    /// For BND/INS (end ≈ start, span < 50 bp), positional proximity ±50 bp is used
    /// instead of reciprocal overlap.
    pub fn query_overlap(
        &self,
        chrom: &str,
        start: u32,
        end: u32,
        sv_type_filter: Option<&str>,
        min_reciprocal: f32,
    ) -> Vec<&SvRecord> {
        let chrom_key = chrom.trim_start_matches("chr");
        let Some(lapper) = self.chroms.get(chrom_key) else { return vec![]; };

        let query_len = end.saturating_sub(start) as f32;

        // BND/INS: span ≤ 1 bp — use proximity search instead
        if query_len <= 1.0 {
            return lapper.find(start.saturating_sub(50), end + 51)
                .filter_map(|iv| {
                    let rec = &self.records[iv.val];
                    if sv_type_matches(rec.sv_type.as_str(), sv_type_filter) { Some(rec) } else { None }
                })
                .collect();
        }

        lapper.find(start.saturating_sub(1), end)
            .filter_map(|iv| {
                let rec = &self.records[iv.val];
                if !sv_type_matches(rec.sv_type.as_str(), sv_type_filter) { return None; }

                let isect_start = start.max(rec.start);
                let isect_end   = end.min(rec.end);
                if isect_end <= isect_start { return None; }

                let isect = (isect_end - isect_start) as f32;
                let db_len = rec.end.saturating_sub(rec.start) as f32;
                if db_len <= 0.0 { return None; }

                let ro_q = isect / query_len;
                let ro_d = isect / db_len;
                if ro_q >= min_reciprocal && ro_d >= min_reciprocal { Some(rec) } else { None }
            })
            .collect()
    }

    /// Best-AF hit (highest allele frequency among overlapping records).
    /// Returns `None` if no records pass the overlap filter.
    pub fn best_hit<'a>(
        &'a self,
        chrom: &str,
        start: u32,
        end: u32,
        sv_type_filter: Option<&str>,
        min_reciprocal: f32,
    ) -> Option<&'a SvRecord> {
        self.query_overlap(chrom, start, end, sv_type_filter, min_reciprocal)
            .into_iter()
            .max_by(|a, b| {
                let af_a = a.af.parse::<f64>().unwrap_or(0.0);
                let af_b = b.af.parse::<f64>().unwrap_or(0.0);
                af_a.partial_cmp(&af_b).unwrap_or(std::cmp::Ordering::Equal)
            })
    }

    pub fn len(&self) -> usize { self.records.len() }
    pub fn is_empty(&self) -> bool { self.records.is_empty() }
}

fn sv_type_matches(rec_type: &str, filter: Option<&str>) -> bool {
    match filter {
        None    => true,
        Some(t) => rec_type.eq_ignore_ascii_case(t) || rec_type == "." || t == ".",
    }
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn make_db_file(content: &str) -> tempfile::NamedTempFile {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        f.write_all(content.as_bytes()).unwrap();
        f
    }

    const SAMPLE_DB: &str = "\
#Chr\tStart\tEnd\tSvType\tAF\tID\tAF_popmax\n\
1\t100000\t200000\tDEL\t0.01\tDEL_1_100\t0.05\n\
1\t150000\t300000\tDEL\t0.005\tDEL_1_150\t0.02\n\
1\t100000\t200000\tDUP\t0.02\tDUP_1_100\t0.08\n\
2\t500000\t600000\tDEL\t0.03\tDEL_2_500\t0.10\n\
";

    #[test]
    fn test_load() {
        let f = make_db_file(SAMPLE_DB);
        let db = SvDb::load(f.path(), "gnomad_sv").unwrap();
        assert_eq!(db.len(), 4);
        assert_eq!(db.headers, vec!["AF_popmax"]);
    }

    #[test]
    fn test_overlap_with_type_filter() {
        let f = make_db_file(SAMPLE_DB);
        let db = SvDb::load(f.path(), "test").unwrap();

        // Query 100k-200k vs DEL records:
        //   DEL 100k-200k (100kb): ro_query=1.0, ro_db=1.0 → PASS
        //   DEL 150k-300k (150kb): isect=50kb, ro_query=0.5, ro_db=0.33 → FAIL (ro_db < 0.5)
        let hits = db.query_overlap("1", 100000, 200000, Some("DEL"), 0.5);
        assert_eq!(hits.len(), 1, "only the exact-match DEL passes 50% reciprocal overlap");

        // Wider query covering both DELs: 100k-350k (250kb)
        //   DEL 100k-200k: isect=100kb, ro_query=0.4, ro_db=1.0 → FAIL (ro_query < 0.5)
        //   DEL 150k-300k: isect=150kb, ro_query=0.6, ro_db=1.0 → PASS
        let hits_wide = db.query_overlap("1", 100000, 350000, Some("DEL"), 0.5);
        assert_eq!(hits_wide.len(), 1);

        // Both DELs pass with a query spanning both at ≥50% each:
        // 100k-300k (200kb):
        //   DEL 100k-200k: isect=100kb, ro_query=0.5, ro_db=1.0 → PASS (ro_query exactly 0.5)
        //   DEL 150k-300k: isect=150kb, ro_query=0.75, ro_db=1.0 → PASS
        let hits_both = db.query_overlap("1", 100000, 300000, Some("DEL"), 0.5);
        assert_eq!(hits_both.len(), 2, "100k-300k query covers both DELs at ≥50%");

        // Same query but DUP type — only 1 DUP record exists
        let hits_dup = db.query_overlap("1", 100000, 200000, Some("DUP"), 0.5);
        assert_eq!(hits_dup.len(), 1);
    }

    #[test]
    fn test_reciprocal_overlap_threshold() {
        let f = make_db_file(SAMPLE_DB);
        let db = SvDb::load(f.path(), "test").unwrap();

        // A small query (10%) that doesn't cover 50% of the DB record
        // query: 1:100000-110000 (10kb), DB record: 1:100000-200000 (100kb)
        // isect = 10kb, ro_query = 10/10 = 1.0, ro_db = 10/100 = 0.1 → FAIL at 0.5
        let hits = db.query_overlap("1", 100000, 110000, Some("DEL"), 0.5);
        assert!(hits.is_empty(), "reciprocal overlap should reject partial coverage");
    }

    #[test]
    fn test_best_hit() {
        let f = make_db_file(SAMPLE_DB);
        let db = SvDb::load(f.path(), "test").unwrap();
        let hit = db.best_hit("1", 100000, 300000, Some("DEL"), 0.5);
        assert!(hit.is_some());
        // highest AF among overlapping DELs should be 0.01
        assert_eq!(hit.unwrap().af, "0.01");
    }

    #[test]
    fn test_no_hit_different_chrom() {
        let f = make_db_file(SAMPLE_DB);
        let db = SvDb::load(f.path(), "test").unwrap();
        let hits = db.query_overlap("3", 100000, 200000, None, 0.5);
        assert!(hits.is_empty());
    }
}
