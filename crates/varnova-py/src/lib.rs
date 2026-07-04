use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use std::path::PathBuf;

use varnova_anno::{annotate_gene, annotate_filter, gene_disease_columns, PhenotypeDb};
use varnova_io::{load_refgene, DbLookup, MrnaDb};
use varnova_anno::gene::annotate_gene_thresh;

// ── Python class: VarnovaAnnotator ────────────────────────────────────────────

/// Main annotator — load once, annotate many times.
///
/// Usage:
///   import varnova
///   ann = varnova.VarnovaAnnotator("humandb/hg38_refGene.txt")
///   ann.add_filter_db("hg38_gnomad41_exome.txt", label="gnomAD_AF",
///                     cache_dir="/home/user/varnova_db")
///   result = ann.annotate_vcf("patient.vcf")
#[pyclass]
struct VarnovaAnnotator {
    index:      varnova_core::GenomeIndex,
    mrna_db:    Option<MrnaDb>,
    dbs:        Vec<DbLookup>,
    db_labels:  Vec<String>,
    pheno_db:   Option<PhenotypeDb>,
    splicing_threshold: u32,
}

#[pymethods]
impl VarnovaAnnotator {
    /// Create annotator. gene_db_path = path to hg38_refGene.txt
    #[new]
    #[pyo3(signature = (gene_db_path, mrna_fa_path=None, splicing_threshold=2))]
    fn new(
        gene_db_path: &str,
        mrna_fa_path: Option<&str>,
        splicing_threshold: u32,
    ) -> PyResult<Self> {
        let gene_path = PathBuf::from(gene_db_path);
        let index = load_refgene(&gene_path)
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;

        let mrna_db = if let Some(path) = mrna_fa_path {
            Some(MrnaDb::load(&PathBuf::from(path))
                .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?)
        } else {
            // auto-detect
            let auto = varnova_io::resolve_mrna_path(&gene_path);
            if let Some(p) = auto {
                MrnaDb::load(&p).ok()
            } else { None }
        };

        // auto-load phenotype DB
        let pheno_db = PhenotypeDb::find_db_dir()
            .and_then(|dir| PhenotypeDb::load(&dir).ok());

        Ok(Self {
            index,
            mrna_db,
            dbs: Vec::new(),
            db_labels: Vec::new(),
            pheno_db,
            splicing_threshold,
        })
    }

    /// Add a filter database (gnomAD, ClinVar, dbSNP, etc.)
    #[pyo3(signature = (db_path, label=None, cache_dir=None))]
    fn add_filter_db(
        &mut self,
        db_path: &str,
        label: Option<&str>,
        cache_dir: Option<&str>,
    ) -> PyResult<()> {
        let path = PathBuf::from(db_path);
        let cache = cache_dir.map(PathBuf::from);
        let db = DbLookup::open_with_cache(&path, cache.as_deref())
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;

        let lbl = label.map(str::to_string)
            .unwrap_or_else(|| path.file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("DB")
                .to_string());

        self.dbs.push(db);
        self.db_labels.push(lbl);
        Ok(())
    }

    /// Annotate a single variant. Returns a dict.
    fn annotate_variant(
        &self,
        py: Python<'_>,
        chrom: &str,
        pos: u32,
        ref_al: &str,
        alt_al: &str,
    ) -> PyResult<PyObject> {
        let variant = varnova_core::types::Variant {
            chrom:        chrom.trim_start_matches("chr").to_string(),
            start:        pos,
            end:          pos + ref_al.len() as u32 - 1,
            ref_al:       ref_al.to_uppercase(),
            alt_al:       alt_al.to_uppercase(),
            info:         None,
            tumor_vaf:    None,
            vcf_original: None,
            sv_type:      None,
            sv_end:       None,
            sv_len:       None,
        };

        let anno = annotate_gene_thresh(&variant, &self.index, self.mrna_db.as_ref(), self.splicing_threshold);

        let d = PyDict::new_bound(py);
        d.set_item("chrom",       &anno.variant.chrom)?;
        d.set_item("start",       anno.variant.start)?;
        d.set_item("end",         anno.variant.end)?;
        d.set_item("ref",         &anno.variant.ref_al)?;
        d.set_item("alt",         &anno.variant.alt_al)?;
        d.set_item("func",        &anno.func_str)?;
        d.set_item("gene",        &anno.gene)?;
        d.set_item("transcript",  &anno.transcript)?;
        d.set_item("exonic_func", &anno.exonic_func)?;
        d.set_item("aa_change",   &anno.aa_change_full)?;

        // filter DB values
        for (db, label) in self.dbs.iter().zip(self.db_labels.iter()) {
            let records = db.lookup(&variant.chrom, variant.start);
            let score = records.first().map(|r| r.score.as_str()).unwrap_or(".");
            d.set_item(label.as_str(), score)?;
        }

        // phenotype columns
        if let Some(ref pdb) = self.pheno_db {
            let cols = gene_disease_columns(Some(pdb), &anno.gene);
            d.set_item("gencc",          &cols[0])?;
            d.set_item("clingen",        &cols[1])?;
            d.set_item("inheritance",    &cols[2])?;
            d.set_item("omim_gene_mim",  &cols[3])?;
            d.set_item("hpo_count",      &cols[4])?;
            d.set_item("disease_names",  &cols[5])?;
            d.set_item("panelapp",       &cols[6])?;
        }

        Ok(d.into())
    }

    /// Annotate all variants in a VCF file. Returns list of dicts.
    fn annotate_vcf(&self, py: Python<'_>, vcf_path: &str) -> PyResult<PyObject> {
        use varnova_io::VcfReader;
        let mut reader = VcfReader::open(&PathBuf::from(vcf_path))
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;

        let results = PyList::empty_bound(py);
        while let Some(variant) = reader.next_variant()
            .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))? {
            let row = self.annotate_variant(py,
                &variant.chrom, variant.start, &variant.ref_al, &variant.alt_al)?;
            results.append(row)?;
        }
        Ok(results.into())
    }

    /// Number of filter databases loaded
    fn num_filter_dbs(&self) -> usize { self.dbs.len() }

    /// Whether phenotype DB is loaded
    fn has_phenotype_db(&self) -> bool { self.pheno_db.is_some() }
}

// ── Module definition ─────────────────────────────────────────────────────────

#[pymodule]
fn varnova(_py: Python<'_>, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<VarnovaAnnotator>()?;
    m.add("__version__", "0.1.0")?;
    m.add("__doc__", "VarNova — fast genomic variant annotation (Rust)")?;
    Ok(())
}
