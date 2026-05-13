//! Gene-disease annotation using HPO, GenCC, and ClinGen.
//! Loaded once at startup, adds 4 columns to every annotated variant:
//!   GenCC_Classification | ClinGen_Validity | HPO_Disease_Count | Disease_Names

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::Result;

// ── Classification enums ───────────────────────────────────────────────────────

/// GenCC gene-disease classification strength
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum GenCCClass {
    Definitive,
    Strong,
    Moderate,
    Limited,
    Disputed,
    Refuted,
    NoKnown,
}

impl GenCCClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Definitive => "Definitive",
            Self::Strong     => "Strong",
            Self::Moderate   => "Moderate",
            Self::Limited    => "Limited",
            Self::Disputed   => "Disputed",
            Self::Refuted    => "Refuted",
            Self::NoKnown    => "No_Known_Disease",
        }
    }
    fn from_str(s: &str) -> Self {
        match s.to_lowercase().as_str() {
            s if s.contains("definitive") => Self::Definitive,
            s if s.contains("strong")     => Self::Strong,
            s if s.contains("moderate")   => Self::Moderate,
            s if s.contains("limited")    => Self::Limited,
            s if s.contains("disputed")   => Self::Disputed,
            s if s.contains("refuted")    => Self::Refuted,
            _                              => Self::NoKnown,
        }
    }
}

// ── Database ───────────────────────────────────────────────────────────────────

#[derive(Debug, Clone)]
pub struct GeneAnno {
    pub gencc:             GenCCClass,
    pub clingen:           String,
    pub hpo_disease_count: u32,
    pub disease_names:     String,
    pub omim_gene_mim:     String,
    pub inheritance:       String,
    /// PanelApp panels containing this gene (Green/Amber), pipe-separated
    /// e.g. "Cardiac arrhythmias(Green)|Hypertrophic cardiomyopathy(Green)"
    pub panelapp_panels:   String,
}

impl Default for GeneAnno {
    fn default() -> Self {
        Self {
            gencc:             GenCCClass::NoKnown,
            clingen:           "No_Known_Disease".into(),
            hpo_disease_count: 0,
            disease_names:     ".".into(),
            omim_gene_mim:     ".".into(),
            inheritance:       ".".into(),
            panelapp_panels:   ".".into(),
        }
    }
}

/// In-memory phenotype database — loaded once at startup
pub struct PhenotypeDb {
    /// gene_symbol (uppercase) → annotation
    pub genes: HashMap<String, GeneAnno>,
}

impl PhenotypeDb {
    /// Load from the phenotype database directory.
    /// Silently skips missing files — partial loading is fine.
    pub fn load(dir: &Path) -> Result<Self> {
        let mut genes: HashMap<String, GeneAnno> = HashMap::new();

        // ── 1. HPO phenotype_to_genes.txt ─────────────────────────────────────
        // Format: HPO_ID \t HPO_name \t gene_entrez_id \t gene_symbol \t disease_id
        // Build: gene → unique disease IDs, gene → representative HPO terms
        let hpo_path = dir.join("phenotype_to_genes.txt");
        if hpo_path.exists() {
            // disease_id → disease_name lookup (will be filled from HPOA if available)
            let mut disease_name_map: HashMap<String, String> = HashMap::new();

            // First pass: collect unique disease IDs and HPO terms per gene
            let mut disease_per_gene: HashMap<String, std::collections::HashSet<String>> = HashMap::new();
            let f = File::open(&hpo_path)?;
            for line in BufReader::new(f).lines() {
                let line = line?;
                if line.starts_with('#') { continue; }
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() < 5 { continue; }
                let gene    = cols[3].to_uppercase();
                let disease = cols[4].to_string(); // e.g. OMIM:232600
                disease_per_gene.entry(gene).or_default().insert(disease);
            }

            // ── 1b. HPOA: build disease_id → disease_name map ─────────────────
            // Format: #DatabaseID \t DiseaseName \t Qualifier \t HPO_ID ...
            let hpoa_path = dir.join("phenotype.hpoa");
            if hpoa_path.exists() {
                let f2 = File::open(&hpoa_path)?;
                for line in BufReader::new(f2).lines() {
                    let line = line?;
                    if line.starts_with('#') { continue; }
                    let cols: Vec<&str> = line.split('\t').collect();
                    if cols.len() < 2 { continue; }
                    let id   = cols[0].to_string();
                    let name = cols[1].to_string();
                    if !name.is_empty() {
                        disease_name_map.entry(id).or_insert(name);
                    }
                }
                log::info!("HPOA: {} disease names loaded", disease_name_map.len());
            }

            for (gene, disease_ids) in &disease_per_gene {
                let entry = genes.entry(gene.clone()).or_default();
                entry.hpo_disease_count = disease_ids.len() as u32;

                // Build disease name string (top 3, semicolon-separated)
                let mut names: Vec<String> = disease_ids.iter()
                    .filter_map(|id| disease_name_map.get(id).cloned())
                    .take(3)
                    .collect();

                // Fallback: use disease IDs if no names available
                if names.is_empty() && !disease_ids.is_empty() {
                    names = disease_ids.iter().take(3).cloned().collect();
                }

                if !names.is_empty() {
                    entry.disease_names = names.join(";");
                }
            }
            log::info!("HPO: {} genes with disease associations", genes.len());
        }

        // ── 2b. OMIM mim2gene.txt ─────────────────────────────────────────────
        // Format: MIM_Number \t Entry_Type \t Entrez_Gene_ID \t Gene_Symbol \t Ensembl_ID
        // Provides gene-level MIM numbers and allows linking to omim.org/entry/MIM
        let mim2gene_candidates = [
            dir.join("mim2gene.txt"),
            // also check parent dirs (user placed it in varnova root)
            dir.parent().and_then(|p| Some(p.join("mim2gene.txt"))).unwrap_or_default(),
            dir.parent().and_then(|p| p.parent()).and_then(|p| Some(p.join("mim2gene.txt"))).unwrap_or_default(),
            std::path::PathBuf::from("/media/drprabudh/m3/varnova/mim2gene.txt"),
        ];

        for mim_path in &mim2gene_candidates {
            if mim_path.exists() {
                let f = File::open(mim_path)?;
                let mut loaded = 0usize;
                for line in BufReader::new(f).lines() {
                    let line = line?;
                    if line.starts_with('#') || line.trim().is_empty() { continue; }
                    let cols: Vec<&str> = line.split('\t').collect();
                    if cols.len() < 4 { continue; }
                    let entry_type = cols[1].trim();
                    if entry_type != "gene" { continue; } // skip phenotype/moved entries
                    let mim_num  = cols[0].trim().to_string();
                    let gene_sym = cols[3].trim().to_uppercase();
                    if gene_sym.is_empty() { continue; }
                    let entry = genes.entry(gene_sym).or_default();
                    entry.omim_gene_mim = mim_num;
                    loaded += 1;
                }
                log::info!("OMIM mim2gene: {} gene MIM numbers loaded from {}",
                           loaded, mim_path.display());
                break;
            }
        }

        // ── 3. GenCC gene-disease classifications ─────────────────────────────
        // TSV: uuid \t gene_curie \t gene_symbol \t disease_curie \t disease_title
        //      \t classification_title \t ...
        let gencc_path = dir.join("gencc_submissions.tsv");
        if gencc_path.exists() {
            let mut best: HashMap<String, (GenCCClass, String, String)> = HashMap::new(); // gene → (class, disease, moi)
            let f = File::open(&gencc_path)?;
            let mut reader = BufReader::new(f);
            let mut header = String::new();
            reader.read_line(&mut header)?;

            // Find column indices from header
            let hdrs: Vec<&str> = header.trim().split('\t').collect();
            let idx_gene    = hdrs.iter().position(|h| h.contains("gene_symbol")).unwrap_or(2);
            let idx_disease = hdrs.iter().position(|h| h.contains("disease_title")).unwrap_or(4);
            let idx_class   = hdrs.iter().position(|h| h.contains("classification_title")).unwrap_or(8);
            let idx_moi     = hdrs.iter().position(|h| *h == "moi_title").unwrap_or(10);

            for line in reader.lines() {
                let line = line?;
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() <= idx_class { continue; }
                let gene    = cols.get(idx_gene).unwrap_or(&"").to_uppercase();
                let disease = cols.get(idx_disease).unwrap_or(&"").to_string();
                let class   = GenCCClass::from_str(cols.get(idx_class).unwrap_or(&""));
                let moi_raw = cols.get(idx_moi).unwrap_or(&"").to_string();
                // Shorten MOI: "autosomal recessive" → "AR", "autosomal dominant" → "AD"
                let moi = shorten_moi(&moi_raw);

                let entry = best.entry(gene.clone()).or_insert((GenCCClass::NoKnown, String::new(), String::new()));
                if class < entry.0 {
                    *entry = (class, disease, moi);
                }
            }

            let loaded = best.len();
            for (gene, (class, disease, moi)) in best {
                let entry = genes.entry(gene).or_default();
                entry.gencc = class;
                if !disease.is_empty() && entry.disease_names == "." {
                    entry.disease_names = disease;
                }
                if moi != "." && entry.inheritance == "." {
                    entry.inheritance = moi;
                }
            }
            log::info!("GenCC: {} genes with classifications", loaded);
        }

        // ── 4. ClinGen gene validity ──────────────────────────────────────────
        // CSV: Gene Symbol,Gene ID,Disease Label,Disease OMIM,SOP,Classification,Online Report,...
        let clingen_path = dir.join("clingen_gene_validity.csv");
        if clingen_path.exists() {
            let mut best: HashMap<String, String> = HashMap::new();
            let f = File::open(&clingen_path)?;
            let mut reader = BufReader::new(f);
            let mut header = String::new();
            reader.read_line(&mut header)?;

            let strength_order = |s: &str| -> u8 {
                let sl = s.to_lowercase();
                if sl.contains("definitive")  { 0 }
                else if sl.contains("strong") { 1 }
                else if sl.contains("moderate") { 2 }
                else if sl.contains("limited")  { 3 }
                else if sl.contains("disputed") { 4 }
                else                            { 5 }
            };

            for line in reader.lines() {
                let line = line?;
                if line.starts_with('#') { continue; }
                // Format: "gene","HGNC_id","disease","MONDO","inheritance","SOP","classification",...
                let cols: Vec<&str> = line.splitn(8, ',').collect();
                if cols.len() < 7 { continue; }
                let gene  = cols[0].trim_matches('"').to_uppercase();
                let class = cols[6].trim_matches('"').to_string();
                let entry = best.entry(gene).or_insert_with(|| "No_Known_Disease".into());
                if strength_order(&class) < strength_order(entry) {
                    *entry = class;
                }
            }

            let loaded = best.len();
            for (gene, class) in best {
                let entry = genes.entry(gene).or_default();
                entry.clingen = class;
            }
            log::info!("ClinGen: {} genes with validity", loaded);
        }

        // ── 5. PanelApp gene panels ───────────────────────────────────────────
        // TSV: gene_symbol TAB panel_id TAB panel_name TAB evidence_level TAB ...
        // evidence_level: 3=Green (high confidence), 2=Amber (moderate)
        let panelapp_path = dir.join("panelapp_genes.tsv");
        if panelapp_path.exists() {
            let mut panel_map: HashMap<String, Vec<String>> = HashMap::new();
            let f = File::open(&panelapp_path)?;
            for line in BufReader::new(f).lines() {
                let line = line?;
                if line.starts_with("gene_symbol") { continue; } // header
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() < 4 { continue; }
                let gene       = cols[0].to_uppercase();
                let panel_name = cols[2].to_string();
                let level      = cols[3].trim();
                let label = if level == "3" {
                    format!("{}(Green)", panel_name)
                } else {
                    format!("{}(Amber)", panel_name)
                };
                panel_map.entry(gene).or_default().push(label);
            }
            let loaded = panel_map.len();
            for (gene, panels) in panel_map {
                let entry = genes.entry(gene).or_default();
                // Show up to 3 panels, pipe-separated
                entry.panelapp_panels = panels.into_iter().take(3).collect::<Vec<_>>().join("|");
            }
            log::info!("PanelApp: {} genes in clinical panels", loaded);
        }

        log::info!("Phenotype DB: {} genes total with disease annotations", genes.len());
        Ok(Self { genes })
    }

    /// Look up a gene — returns default (No_Known_Disease) if not found
    pub fn get(&self, gene_symbol: &str) -> GeneAnno {
        self.genes.get(&gene_symbol.to_uppercase())
            .cloned()
            .unwrap_or_default()
    }

    pub fn len(&self) -> usize { self.genes.len() }
    pub fn is_empty(&self) -> bool { self.genes.is_empty() }

    /// Attempt to find the database directory from standard locations
    pub fn find_db_dir() -> Option<PathBuf> {
        let candidates = [
            std::env::var("VARNOVA_PHENOTYPE_DB").ok().map(PathBuf::from),
            dirs_next_home().map(|h| h.join("varnova_db/phenotype")),
            Some(PathBuf::from("/home/drprabudh/varnova_db/phenotype")),
        ];
        for c in candidates.into_iter().flatten() {
            if c.join("phenotype_to_genes.txt").exists()
                || c.join("gencc_submissions.tsv").exists() {
                return Some(c);
            }
        }
        None
    }
}

fn dirs_next_home() -> Option<PathBuf> {
    std::env::var("HOME").ok().map(PathBuf::from)
}

/// Shorten OMIM/GenCC inheritance mode to standard abbreviation
fn shorten_moi(s: &str) -> String {
    let sl = s.to_lowercase();
    if sl.contains("autosomal dominant")          { "AD".into() }
    else if sl.contains("autosomal recessive")    { "AR".into() }
    else if sl.contains("x-linked dominant")      { "XLD".into() }
    else if sl.contains("x-linked recessive")     { "XLR".into() }
    else if sl.contains("x-linked")               { "XL".into() }
    else if sl.contains("mitochondrial")          { "MT".into() }
    else if sl.contains("y-linked")               { "YL".into() }
    else if sl.contains("semidominant")           { "SD".into() }
    else if sl.is_empty()                         { ".".into() }
    else                                          { s.to_string() }
}

/// Compute phenotype score (0.0–1.0) for a gene given patient HPO terms.
/// Higher = gene more likely to cause the patient's phenotype.
pub fn phenotype_score(db: &PhenotypeDb, gene: &str, patient_hpo_terms: &[String]) -> f64 {
    if patient_hpo_terms.is_empty() { return 0.0; }
    let anno = db.get(gene);

    // Base score from evidence strength
    let evidence_base = match anno.gencc {
        GenCCClass::Definitive => 1.0,
        GenCCClass::Strong     => 0.8,
        GenCCClass::Moderate   => 0.6,
        GenCCClass::Limited    => 0.4,
        _                      => 0.0,
    };
    if evidence_base == 0.0 { return 0.0; }

    // HPO term overlap: count how many patient terms match gene's HPO diseases
    let gene_upper = gene.to_uppercase();
    let gene_entry = db.genes.get(&gene_upper);

    let hpo_overlap = if let Some(entry) = gene_entry {
        // Simple overlap: patient terms that appear in the gene's disease associations
        // In full implementation, uses semantic similarity via hp.obo ontology
        let gene_diseases_str = &entry.disease_names;
        let matches = patient_hpo_terms.iter()
            .filter(|t| gene_diseases_str.to_lowercase().contains(&t.to_lowercase()))
            .count();
        if matches > 0 {
            (matches as f64 / patient_hpo_terms.len() as f64).min(1.0)
        } else {
            // Gene has HPO associations — give partial credit even without exact match
            if entry.hpo_disease_count > 0 { 0.1 } else { 0.0 }
        }
    } else { 0.0 };

    // Combined score: evidence strength × HPO relevance
    let score = evidence_base * (0.5 + 0.5 * hpo_overlap);
    (score * 1000.0).round() / 1000.0  // round to 3 decimal places
}

/// Seven output column values for a gene (OMIM + phenotype + disease + PanelApp)
pub fn gene_disease_columns(db: Option<&PhenotypeDb>, gene: &str) -> [String; 7] {
    let anno = db.map(|d| d.get(gene)).unwrap_or_default();
    [
        anno.gencc.as_str().to_string(),    // GenCC_Classification
        anno.clingen,                        // ClinGen_Validity
        anno.inheritance,                    // OMIM_Inheritance
        anno.omim_gene_mim,                  // OMIM_Gene_MIM
        anno.hpo_disease_count.to_string(),  // HPO_Disease_Count
        anno.disease_names,                  // Disease_Names
        anno.panelapp_panels,                // PanelApp_Panels
    ]
}
