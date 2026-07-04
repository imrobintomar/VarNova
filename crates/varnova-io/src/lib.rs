pub mod binary_idx;
pub mod db;
pub mod db_versions;
pub mod fasta;
pub mod mrna;
pub mod mt_db;
pub mod refgene;
pub mod sv_db;
pub mod vcf;

pub use binary_idx::{build_from_annovar_idx, build_from_txt};

/// Resolve mRNA FASTA path alongside a gene DB file.
pub fn resolve_mrna_path(gene_db: &std::path::Path) -> Option<std::path::PathBuf> {
    if let Some(stem) = gene_db.file_stem().and_then(|s| s.to_str()) {
        let mrna = gene_db.with_file_name(format!("{}Mrna.fa", stem));
        if mrna.exists() { return Some(mrna); }
    }
    None
}

pub use db::DbLookup;
pub use fasta::IndexedFasta;
pub use mrna::MrnaDb;
pub use mt_db::MtDb;
pub use refgene::load_refgene;
pub use sv_db::SvDb;
pub use vcf::VcfReader;
