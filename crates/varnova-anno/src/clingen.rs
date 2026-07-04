//! ClinGen Dosage Sensitivity gene-level lookup.
//!
//! Scores (0-3, 30, 40):
//!   0  = No evidence
//!   1  = Little evidence
//!   2  = Emerging evidence
//!   3  = Sufficient evidence (clinically actionable)
//!   30 = Gene associated with autosomal recessive phenotype (not scored for dosage)
//!   40 = Dosage sensitivity unlikely
//!   .  = Not curated / not in database
//!
//! Download:
//!   https://search.clinicalgenome.org/kb/gene-dosage
//!   wget -O ClinGen_gene_curation_list_GRCh38.tsv \
//!     https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv

use std::collections::HashMap;
use std::path::Path;
use anyhow::Result;

pub struct ClingenScores {
    pub hi: String,
    pub ts: String,
}

pub struct ClingenDb {
    genes: HashMap<String, ClingenScores>,
}

impl ClingenDb {
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| anyhow::anyhow!("cannot read ClinGen DB {}: {e}", path.display()))?;

        let mut iter = text.lines().peekable();

        // Skip leading ## lines; the first line starting with '#' is the header
        while iter.peek().map(|l| l.starts_with("##")).unwrap_or(false) {
            iter.next();
        }

        // Parse header to find column positions
        let header = iter.next().unwrap_or("");
        let cols: Vec<&str> = header.split('\t').collect();

        let find = |names: &[&str]| -> usize {
            names.iter()
                .find_map(|n| cols.iter().position(|c| c.trim_start_matches('#').trim() == *n))
                .unwrap_or(usize::MAX)
        };

        let gene_col = find(&["Gene Symbol", "gene", "GENE_SYMBOL"]);
        let hi_col   = find(&["Haploinsufficiency Score", "HI_score", "haploinsufficiency_score"]);
        let ts_col   = find(&["Triplosensitivity Score",  "TS_score", "triplosensitivity_score"]);

        // Sane fallbacks for the standard ClinGen TSV column layout
        let gene_col = if gene_col == usize::MAX { 0 } else { gene_col };
        let hi_col   = if hi_col   == usize::MAX { 4 } else { hi_col };
        let ts_col   = if ts_col   == usize::MAX { 7 } else { ts_col };

        let mut genes: HashMap<String, ClingenScores> = HashMap::new();

        for line in iter {
            if line.is_empty() || line.starts_with('#') { continue; }
            let fields: Vec<&str> = line.split('\t').collect();
            let gene = match fields.get(gene_col) {
                Some(g) if !g.trim().is_empty() && *g != "." => g.trim().to_string(),
                _ => continue,
            };
            let hi = normalize_score(fields.get(hi_col).copied().unwrap_or(""));
            let ts = normalize_score(fields.get(ts_col).copied().unwrap_or(""));
            genes.insert(gene, ClingenScores { hi, ts });
        }

        log::info!("ClinGen dosage DB: {} gene entries from {}", genes.len(), path.display());
        Ok(Self { genes })
    }

    /// Returns (haploinsufficiency_score, triplosensitivity_score).
    /// Both are "." when the gene is not in the database.
    pub fn lookup(&self, gene: &str) -> (&str, &str) {
        match self.genes.get(gene) {
            Some(s) => (s.hi.as_str(), s.ts.as_str()),
            None    => (".", "."),
        }
    }

    pub fn len(&self)     -> usize { self.genes.len() }
    pub fn is_empty(&self) -> bool { self.genes.is_empty() }
}

// Normalise both numeric-string and text-description forms to short codes
fn normalize_score(raw: &str) -> String {
    let s = raw.trim();
    match s {
        "" | "NA" | "N/A" | "Not yet evaluated" => ".".to_string(),
        "0" | "No Evidence for Haploinsufficiency"
           | "No Evidence for Triplosensitivity"    => "0".to_string(),
        "1" | "Little Evidence for Haploinsufficiency"
           | "Little Evidence for Triplosensitivity" => "1".to_string(),
        "2" | "Emerging Evidence for Haploinsufficiency"
           | "Emerging Evidence for Triplosensitivity" => "2".to_string(),
        "3" | "Sufficient Evidence for Haploinsufficiency"
           | "Sufficient Evidence for Triplosensitivity" => "3".to_string(),
        "30" => "30".to_string(),
        "40" | "Dosage Sensitivity Unlikely" => "40".to_string(),
        other => other.to_string(),
    }
}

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
#Gene Symbol\tGene ID\tcytoBand\tGenomic Location GRCh38\tHaploinsufficiency Score\tHaploinsufficiency Description\tHaploinsufficiency PMID\tTriplosensitivity Score\tTriplosensitivity Description\tTriplosensitivity PMID\n\
BRCA1\t672\t17q21.31\tchr17:43044295-43125483\t3\tSufficient Evidence for Haploinsufficiency\t1234567\t0\tNo Evidence for Triplosensitivity\t\n\
TP53\t7157\t17p13.1\tchr17:7661779-7687550\t3\tSufficient Evidence for Haploinsufficiency\t\t0\tNo Evidence for Triplosensitivity\t\n\
MECP2\t4204\tXq28\tchrX:154021572-154137103\t3\tSufficient Evidence for Haploinsufficiency\t\t3\tSufficient Evidence for Triplosensitivity\t\n\
";

    #[test]
    fn test_load_and_lookup() {
        let f = write_temp(SAMPLE);
        let db = ClingenDb::load(f.path()).unwrap();
        assert_eq!(db.len(), 3);

        let (hi, ts) = db.lookup("BRCA1");
        assert_eq!(hi, "3");
        assert_eq!(ts, "0");

        let (hi, ts) = db.lookup("MECP2");
        assert_eq!(hi, "3");
        assert_eq!(ts, "3");
    }

    #[test]
    fn test_missing_gene() {
        let f = write_temp(SAMPLE);
        let db = ClingenDb::load(f.path()).unwrap();
        let (hi, ts) = db.lookup("UNKNOWN");
        assert_eq!(hi, ".");
        assert_eq!(ts, ".");
    }

    #[test]
    fn test_text_score_normalisation() {
        assert_eq!(normalize_score("Sufficient Evidence for Haploinsufficiency"), "3");
        assert_eq!(normalize_score("Dosage Sensitivity Unlikely"), "40");
        assert_eq!(normalize_score(""), ".");
        assert_eq!(normalize_score("NA"), ".");
    }
}
