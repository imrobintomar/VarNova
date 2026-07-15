use std::collections::HashMap;
use std::path::Path;
use anyhow::Result;

#[derive(Clone)]
pub struct ConstraintScores {
    pub pli:   String,
    pub loeuf: String,
    pub mis_z: String,
    pub syn_z: String,
}

pub struct ConstraintDb {
    genes: HashMap<String, ConstraintScores>,
}

impl ConstraintDb {
    /// Load gnomAD constraint metrics TSV (v2.1.1 or v4.1 format — plain text).
    /// If your file is bgzipped (.tsv.bgz), decompress it first:
    ///   bgzip -d gnomad.v4.1.constraint_metrics.tsv.bgz
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| anyhow::anyhow!("cannot read {}: {e}", path.display()))?;
        Self::parse(&text, path)
    }

    fn parse(text: &str, path: &Path) -> Result<Self> {
        let mut lines = text.lines().peekable();

        // Skip comment lines
        while lines.peek().map(|l| l.starts_with('#')).unwrap_or(false) {
            lines.next();
        }

        let header = lines.next()
            .ok_or_else(|| anyhow::anyhow!("empty constraint file: {}", path.display()))?;
        let cols: Vec<&str> = header.split('\t').collect();

        let find = |names: &[&str]| -> Option<usize> {
            names.iter().find_map(|n| cols.iter().position(|c| *c == *n))
        };

        let gene_col  = find(&["gene", "gene_name", "symbol"])
            .ok_or_else(|| anyhow::anyhow!("constraint file has no recognisable gene column\nfound: {}", &cols[..5.min(cols.len())].join(", ")))?;

        // gnomAD v4.1 uses "mane_select"; v2.1.1 uses "canonical"
        let canonical_col = find(&["mane_select", "canonical"]);
        let pli_col       = find(&["lof.pLI", "pLI"]);
        let loeuf_col     = find(&["lof.oe_ci.upper", "oe_lof_upper", "lof.oe_ci_upper"]);
        let mis_z_col     = find(&["mis.z_score", "mis_z", "mis_z_score"]);
        let syn_z_col     = find(&["syn.z_score", "syn_z", "syn_z_score"]);

        let get = |fields: &[&str], idx: Option<usize>| -> String {
            idx.and_then(|i| fields.get(i))
               .copied()
               .filter(|v| !v.is_empty() && *v != "NA" && *v != "nan" && *v != "NaN")
               .unwrap_or(".")
               .to_string()
        };

        let mut genes: HashMap<String, ConstraintScores> = HashMap::new();

        for line in lines {
            if line.is_empty() { continue; }
            let fields: Vec<&str> = line.split('\t').collect();
            let gene = match fields.get(gene_col) {
                Some(g) if !g.is_empty() && *g != "NA" => g.to_string(),
                _ => continue,
            };

            // Prefer MANE Select / canonical; fall back to first-seen per gene
            let is_canonical = canonical_col.map(|ci| {
                matches!(fields.get(ci).copied(), Some("true" | "True" | "TRUE" | "1"))
            }).unwrap_or(true); // if no canonical column, all rows qualify

            if !is_canonical && genes.contains_key(&gene) {
                continue;
            }

            let scores = ConstraintScores {
                pli:   get(&fields, pli_col),
                loeuf: get(&fields, loeuf_col),
                mis_z: get(&fields, mis_z_col),
                syn_z: get(&fields, syn_z_col),
            };
            genes.insert(gene, scores);
        }

        log::info!("constraint DB: {} genes from {}", genes.len(), path.display());
        Ok(Self { genes })
    }

    pub fn len(&self) -> usize { self.genes.len() }
    pub fn is_empty(&self) -> bool { self.genes.is_empty() }

    /// Return (LOEUF, mis_z) for `gene`, or None if not in the DB.
    /// LOEUF < 0.35 = strongly constrained; > 0.65 = mild; > 1.0 = tolerant.
    pub fn constraint_for(&self, gene: &str) -> Option<(f64, f64)> {
        let s = self.genes.get(gene)?;
        let loeuf = s.loeuf.parse::<f64>().ok()?;
        let mis_z = s.mis_z.parse::<f64>().unwrap_or(0.0);
        Some((loeuf, mis_z))
    }
}

pub fn constraint_tsv_header() -> &'static str {
    "gnomAD_pLI\tgnomAD_LOEUF\tgnomAD_mis_z\tgnomAD_syn_z"
}

/// Return the four constraint columns for `gene`, or ".\t.\t.\t." if not found.
pub fn constraint_columns(db: Option<&ConstraintDb>, gene: &str) -> String {
    let Some(db) = db else {
        return ".\t.\t.\t.".to_string();
    };
    match db.genes.get(gene) {
        Some(s) => {
            let pli   = if s.pli.is_empty()   || s.pli   == "." { "." } else { s.pli.as_str()   };
            let loeuf = if s.loeuf.is_empty() || s.loeuf == "." { "." } else { s.loeuf.as_str() };
            let mis_z = if s.mis_z.is_empty() || s.mis_z == "." { "." } else { s.mis_z.as_str() };
            let syn_z = if s.syn_z.is_empty() || s.syn_z == "." { "." } else { s.syn_z.as_str() };
            format!("{pli}\t{loeuf}\t{mis_z}\t{syn_z}")
        }
        None => ".\t.\t.\t.".to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn make_v2_tsv() -> String {
        "gene\ttranscript\tcanonical\tpLI\toe_lof_upper\tmis_z\tsyn_z\n\
         BRCA1\tNM_007294\ttrue\t0.99\t0.12\t3.1\t-0.5\n\
         TP53\tNM_000546\ttrue\t0.97\t0.08\t2.9\t-0.3\n\
         OTHER\tNM_111111\tfalse\t0.10\t1.50\t0.1\t0.0\n"
            .to_string()
    }

    fn make_v4_tsv() -> String {
        "gene\ttranscript\tmane_select\tlof.pLI\tlof.oe_ci.upper\tmis.z_score\tsyn.z_score\n\
         BRCA2\tNM_000059.4\tTrue\t0.95\t0.18\t2.7\t-0.2\n\
         BRCA2\tNM_000059.5\tFalse\t0.80\t0.30\t2.0\t0.1\n"
            .to_string()
    }

    fn write_temp(content: &str) -> tempfile::NamedTempFile {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        f.write_all(content.as_bytes()).unwrap();
        f
    }

    #[test]
    fn test_v2_format() {
        let f = write_temp(&make_v2_tsv());
        let db = ConstraintDb::load(f.path()).unwrap();
        // BRCA1 + TP53 (canonical=true), OTHER (canonical=false but no canonical row exists,
        // so first-seen row is used as fallback — intentional behaviour for genes with no
        // MANE/canonical transcript in the constraint file)
        assert_eq!(db.len(), 3);

        let cols = constraint_columns(Some(&db), "BRCA1");
        assert_eq!(cols, "0.99\t0.12\t3.1\t-0.5");

        let missing = constraint_columns(Some(&db), "UNKNOWN");
        assert_eq!(missing, ".\t.\t.\t.");
    }

    #[test]
    fn test_v4_format() {
        let f = write_temp(&make_v4_tsv());
        let db = ConstraintDb::load(f.path()).unwrap();
        assert_eq!(db.len(), 1); // BRCA2 with mane_select=True only

        let cols = constraint_columns(Some(&db), "BRCA2");
        assert_eq!(cols, "0.95\t0.18\t2.7\t-0.2");
    }

    #[test]
    fn test_none_db() {
        let cols = constraint_columns(None, "BRCA1");
        assert_eq!(cols, ".\t.\t.\t.");
    }
}
