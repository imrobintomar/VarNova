use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use rayon::prelude::*;

mod report;
use report::RunStats;

use varnova_anno::{annotate_filter, annotate_gene, gene::{annotate_gene_thresh, load_mane_select},
                  PhenotypeDb, gene_disease_columns, phenotype::phenotype_score,
                  classify_acmg, load_pvs1_lof_genes, load_gene_aliases, load_pp2_genes, load_bp1_genes, load_ps1_pm5_db,
                  annotate_sv, sv_tsv_header, sv_to_tsv_line,
                  annotate_mt, mt_tsv_header, mt_to_tsv_line, MtDbs,
                  ClingenDb,
                  ConstraintDb, constraint_tsv_header, constraint_columns};
use varnova_core::types::VariantClass;
use varnova_io::{build_from_annovar_idx, build_from_txt, load_refgene, DbLookup, MrnaDb, MtDb, SvDb, VcfReader};
use varnova_io::db_versions::check_db_versions;

// ── Config file (~/.varnova.toml) ────────────────────────────────────────────

#[derive(serde::Deserialize, Default)]
struct VarnovaConfig {
    gene_db:      Option<String>,
    cache_dir:    Option<String>,
    threads:      Option<usize>,
    phenotype_db: Option<String>,
    mane_file:    Option<String>,
}

fn load_config() -> VarnovaConfig {
    let home = std::env::var("HOME").unwrap_or_default();
    let config_path = std::path::Path::new(&home).join(".varnova.toml");
    if config_path.exists() {
        if let Ok(content) = std::fs::read_to_string(&config_path) {
            if let Ok(cfg) = toml::from_str::<VarnovaConfig>(&content) {
                log::info!("config loaded from ~/.varnova.toml");
                return cfg;
            }
        }
    }
    VarnovaConfig::default()
}

// ── DB path resolver ──────────────────────────────────────────────────────────

/// Expand comma-separated DB specs into resolved absolute PathBufs.
/// Bare filenames (no path separator) are looked up in `db_dir` first,
/// then the current working directory.
/// Resolve DB filenames to absolute paths.
/// Clap already splits on commas via value_delimiter — each entry is one filename.
/// Bare filenames (no directory) are looked up next to the gene DB, then CWD.
/// Parse a numeric score that may be "." (missing) or dbNSFP-style
/// semicolon/comma-separated multi-transcript values (e.g. "0.5;0.7,.").
/// Returns the first parseable value.
fn parse_first_score(s: &str) -> Option<f64> {
    if s.is_empty() || s == "." { return None; }
    s.split(|c| c == ';' || c == ',')
        .find_map(|p| p.trim().parse::<f64>().ok())
}

fn resolve_db_paths(raw: &[String], db_dir: &std::path::Path) -> Result<Vec<PathBuf>> {
    let mut out = Vec::new();
    for name in raw {
        let name = name.trim();
        if name.is_empty() { continue; }
        let p = PathBuf::from(name);
        let resolved = if p.is_absolute() || p.components().count() > 1 {
            // explicit path — use as-is
            p
        } else {
            // bare filename — look next to gene DB first
            let sibling = db_dir.join(name);
            if sibling.exists() {
                sibling
            } else {
                p  // will fail exists() check below with a clear error
            }
        };
        if !resolved.exists() {
            anyhow::bail!(
                "DB file not found: '{}'\nSearched in: {}\nTip: use a full path or run from the DB directory",
                name, db_dir.display()
            );
        }
        out.push(resolved);
    }
    Ok(out)
}

// ── mRNA FASTA resolver ───────────────────────────────────────────────────────

/// Resolve mRNA FASTA path.
/// Priority:
///   1. Explicit --mrna-fa override
///   2. Auto-detected from gene DB name (hg38_refGene.txt → hg38_refGeneMrna.fa)
///   3. None — warn and fall back to nonsynonymous_SNV for all coding SNVs
fn resolve_mrna(gene_db: &std::path::Path, override_path: Option<&PathBuf>) -> Option<PathBuf> {
    if let Some(p) = override_path {
        return Some(p.clone());
    }

    // auto-detect: replace .txt with Mrna.fa in the same directory
    // hg38_refGene.txt      → hg38_refGeneMrna.fa
    // hg38_ensGene.txt      → hg38_ensGeneMrna.fa
    // hg38_knownGene.txt    → hg38_knownGeneMrna.fa
    if let Some(stem) = gene_db.file_stem().and_then(|s| s.to_str()) {
        let mrna_name = format!("{}Mrna.fa", stem);
        let mrna_path = gene_db.with_file_name(mrna_name);
        if mrna_path.exists() {
            log::info!(
                "auto-detected mRNA FASTA: {}",
                mrna_path.display()
            );
            return Some(mrna_path);
        }
    }

    log::warn!(
        "mRNA FASTA not found for {} — coding SNVs will be classified as \
         nonsynonymous_SNV without synonymous/stopgain distinction. \
         Add hg38_refGeneMrna.fa alongside the gene DB to enable codon-aware annotation.",
        gene_db.file_name().unwrap_or_default().to_str().unwrap_or("")
    );
    None
}

// ── CLI definition ────────────────────────────────────────────────────────────

#[derive(Parser)]
#[command(
    name    = "varnova",
    version = env!("CARGO_PKG_VERSION"),
    author  = "Robin Kumar (AIIMS, New Delhi) | ORCID: 0009-0002-9084-2019",
    about   = "VarNova — high-performance genomic variant annotator written in Rust",
    long_about = "\
VarNova annotates genomic variants (SNVs, indels, block substitutions) against
gene databases (refGene, knownGene, ensGene) and filter databases (gnomAD,
ClinVar, dbSNP, dbNSFP, COSMIC, etc.).

It is a high-performance replacement for ANNOVAR, delivering the same results
10–20x faster through memory-mapped I/O, interval-tree gene indexing, and
multi-core parallelism via Rayon.

DATABASES (download to your humandb/ directory):
  Gene DBs    hg38_refGene.txt       UCSC RefSeq gene definitions
              hg38_ensGene.txt       Ensembl gene definitions
              hg38_knownGene.txt     UCSC KnownGene definitions

  Filter DBs  hg38_gnomad41_exome.txt    gnomAD v4.1.1 exome allele frequencies
              hg38_gnomad41_genome.txt   gnomAD v4.1.1 genome allele frequencies
              hg38_clinvar_20260606.txt  ClinVar clinical significance
              hg38_avsnp151.txt          dbSNP 151 variant IDs
              hg38_dbnsfp47a.txt         dbNSFP 4.7a functional scores
              hg38_cosmic84_coding.txt   COSMIC somatic mutations

QUICK START:
  # 1. Gene annotation only
  varnova gene -i patient.vcf -d humandb/hg38_refGene.txt -o out.tsv

  # 2. Full pipeline (gene + gnomAD + ClinVar)
  varnova table -i patient.vcf \\
    --gene-db humandb/hg38_refGene.txt \\
    --filter-db humandb/hg38_gnomad41_exome.txt \\
    --filter-db humandb/hg38_clinvar_20260606.txt \\
    --label gnomAD_AF --label ClinVar \\
    -o annotated.tsv -v",
    after_help = "Run 'varnova <COMMAND> --help' for detailed options and examples.",
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,

    /// Verbosity (-v = info, -vv = debug)
    #[arg(short, long, action = clap::ArgAction::Count, global = true)]
    verbose: u8,
}

#[derive(Subcommand)]
enum Commands {
    /// Gene-based annotation (refGene / knownGene / ensGene)
    Gene(GeneArgs),

    /// Filter-based annotation against a single DB (gnomAD, ClinVar, dbSNP ...)
    Filter(FilterArgs),

    /// Full pipeline: gene annotation + one or more filter DBs in one pass
    Table(TableArgs),

    /// Build binary index (.vnidx) for filter databases — eliminates RAM usage
    Index(IndexArgs),

    /// Convert .txt DB to self-contained .vnidx (embeds data — .txt not needed at runtime)
    Convert(ConvertArgs),

    /// Download annotation databases directly — no ANNOVAR installation required
    Download(DownloadArgs),

    /// Show worked examples for all subcommands
    Examples,
}

// ── Gene subcommand ───────────────────────────────────────────────────────────

#[derive(Parser)]
#[command(
    about = "Annotate variants with gene-based functional consequences",
    long_about = "\
Annotates every variant in the input VCF against a UCSC-format gene database
and assigns a functional consequence to each one.

OUTPUT COLUMNS:
  CHROM   Chromosome (without 'chr' prefix)
  START   Variant start position (1-based)
  END     Variant end position (1-based)
  REF     Reference allele
  ALT     Alternate allele
  FUNC    Functional class (see below)
  GENE    Gene symbol (e.g. BRCA1)
  DETAIL  Transcript detail (e.g. NM_007294:splicing)

FUNCTIONAL CLASSES (FUNC column), ordered by severity:
  frameshift_insertion        Insertion causing reading frame shift
  frameshift_deletion         Deletion causing reading frame shift
  frameshift_block_subst      Block substitution causing frame shift
  stopgain                    Variant introduces a premature stop codon
  stoploss                    Variant removes a stop codon
  startloss                   Variant disrupts the start codon (ATG)
  nonsynonymous_SNV           Missense — amino acid change
  splicing                    Within 2 bp of an exon boundary
  synonymous_SNV              Silent — same amino acid
  UTR5                        In 5' untranslated region
  UTR3                        In 3' untranslated region
  intronic                    In an intron
  ncRNA                       In a non-coding RNA gene
  upstream                    Within 1 kb upstream of transcript start
  downstream                  Within 300 bp downstream of transcript end
  intergenic                  Between genes",
    after_help = "\
EXAMPLES:
  # Annotate against RefSeq genes, write to file
  varnova gene -i patient.vcf -d humandb/hg38_refGene.txt -o out.tsv

  # Use Ensembl genes, verbose progress, 8 threads
  varnova gene -i cohort.vcf -d humandb/hg38_ensGene.txt -o out.tsv -t 8 -v

  # Stream to stdout and pipe to grep (filter stopgains)
  varnova gene -i patient.vcf -d humandb/hg38_refGene.txt | grep stopgain",
)]
struct GeneArgs {
    /// Input VCF file (use '-' for stdin). Use '-' to read from stdin (pipe support)
    #[arg(short = 'i', long, value_name = "VCF")]
    input: PathBuf,

    /// Gene database file — hg38_refGene.txt, hg38_ensGene.txt, hg38_knownGene.txt
    #[arg(short = 'd', long, value_name = "REFGENE_TXT")]
    db: PathBuf,

    /// mRNA FASTA override — auto-detected from --db path by default
    /// (hg38_refGene.txt → hg38_refGeneMrna.fa in the same directory)
    /// Use this flag only if your mRNA FASTA is in a different location
    #[arg(long, value_name = "MRNA_FA")]
    mrna_fa: Option<PathBuf>,

    /// Output TSV file (omit to write to stdout)
    #[arg(short = 'o', long, value_name = "FILE")]
    out: Option<PathBuf>,

    /// Number of parallel threads (0 = use all available CPU cores)
    #[arg(short = 't', long, value_name = "N", default_value = "0")]
    threads: usize,

    /// Disable mRNA FASTA auto-detection and codon-aware classification.
    /// Gene annotation runs without synonymous/stopgain distinction.
    /// Use this for pure speed benchmarking.
    #[arg(long = "no-mrna")]
    no_mrna: bool,

    /// Distance from exon boundary to call splicing variant (default: 2 bp)
    #[arg(long = "splicing-threshold", value_name = "BP", default_value = "2")]
    splicing_threshold: u32,
}

// ── Filter subcommand ─────────────────────────────────────────────────────────

#[derive(Parser)]
#[command(
    about = "Look up variants in a single filter database (gnomAD, ClinVar, dbSNP ...)",
    long_about = "\
Looks up each variant in the input VCF against one ANNOVAR-format filter
database. Outputs the score/annotation for matched variants and '.' for
variants not found in the database.

Use 'varnova table' to combine gene annotation + multiple filter DBs in
a single pass.

OUTPUT COLUMNS:
  CHROM   Chromosome
  START   Start position (1-based)
  END     End position (1-based)
  REF     Reference allele
  ALT     Alternate allele
  <LABEL> Score/annotation from the database (set with --label)
  FOUND   YES if the variant was found in the DB, NO otherwise

SUPPORTED DATABASE TYPES:
  Population frequency   hg38_gnomad41_exome.txt, hg38_gnomad41_genome.txt
                         hg38_avsnp151.txt, hg38_esp6500siv2_all.txt
  Clinical               hg38_clinvar_20260606.txt, hg38_intervar_20180118.txt
  Functional scores      hg38_dbnsfp47a.txt, hg38_revel.txt, hg38_mcap.txt
  Somatic                hg38_Cosmic_GenomeScreensMutant_v100.txt
  Splicing               hg38_dbscsnv11.txt",
    after_help = "\
EXAMPLES:
  # Look up gnomAD allele frequencies
  varnova filter -i patient.vcf -d humandb/hg38_gnomad41_exome.txt -l gnomAD_AF

  # Look up ClinVar, write to file
  varnova filter -i patient.vcf -d humandb/hg38_clinvar_20260606.txt \\
    -l ClinVar_Sig -o clinvar_hits.tsv

  # Filter to only variants found in ClinVar (pipe to awk)
  varnova filter -i patient.vcf -d humandb/hg38_clinvar_20260606.txt -l ClinVar \\
    | awk -F'\\t' '$7==\"YES\"'",
)]
struct FilterArgs {
    /// Input VCF file (use '-' for stdin)
    #[arg(short = 'i', long, value_name = "VCF")]
    input: PathBuf,

    /// Filter database file (ANNOVAR tab-separated format with .idx)
    #[arg(short = 'd', long, value_name = "DB_TXT")]
    db: PathBuf,

    /// Output TSV file (omit to write to stdout)
    #[arg(short = 'o', long, value_name = "FILE")]
    out: Option<PathBuf>,

    /// Column header label for the score column (e.g. gnomAD_AF, ClinVar_Sig)
    #[arg(short = 'l', long, value_name = "LABEL", default_value = "SCORE")]
    label: String,
}

// ── Table subcommand ──────────────────────────────────────────────────────────

#[derive(Parser)]
#[command(
    about = "Full annotation pipeline: gene + multiple filter DBs in one pass",
    long_about = "\
Runs gene-based annotation and any number of filter database lookups in a
single pass over the input VCF. This is the main command for clinical and
research variant annotation workflows.

All filter databases are queried in parallel per variant using Rayon, making
this significantly faster than running gene and filter separately.

OUTPUT COLUMNS:
  CHROM    Chromosome
  START    Start position (1-based)
  END      End position (1-based)
  REF      Reference allele
  ALT      Alternate allele
  FUNC     Functional consequence (same as 'varnova gene')
  GENE     Gene symbol
  DETAIL   Transcript-level detail
  <labels> One column per --filter-db, labelled by --label (in order)

TIPS:
  • Always pair --filter-db and --label flags in the same order
  • If --label is omitted, the filename stem is used as the column header
  • Use -v to see loading progress and per-100k variant counts
  • Use -t to control thread count (default: all cores)",
    after_help = "\
EXAMPLES:
  # Gene + gnomAD + ClinVar (most common workflow)
  varnova table -i patient.vcf \\
    --gene-db   humandb/hg38_refGene.txt \\
    --filter-db humandb/hg38_gnomad41_exome.txt \\
    --filter-db humandb/hg38_clinvar_20260606.txt \\
    --label gnomAD_AF --label ClinVar \\
    -o annotated.tsv -v

  # Somatic tumor annotation (MuTect2 / Strelka2 VCF)
  varnova table -i tumor.vcf --mode somatic \\
    --gene-db   humandb/hg38_refGene.txt \\
    --filter-db humandb/hg38_gnomad41_exome.txt \\
    --filter-db humandb/hg38_clinvar_20260606.txt \\
    --filter-db humandb/hg38_Cosmic_GenomeScreensMutant_v100.txt \\
    --label gnomAD_AF --label ClinVar --label COSMIC \\
    -o tumor_annotated.tsv -t 16 -vv
  # Adds TUMOR_VAF, GERMLINE_FILTER, VICC_TIER columns automatically

  # Tumor-normal pair (specify which VCF sample column is tumor)
  varnova table -i tumor_normal.vcf --mode somatic --tumor-sample TUMOR \\
    --gene-db humandb/hg38_refGene.txt \\
    --filter-db humandb/hg38_gnomad41_exome.txt -o out.tsv

  # Use Ensembl genes instead of RefSeq
  varnova table -i patient.vcf \\
    --gene-db   humandb/hg38_ensGene.txt \\
    --filter-db humandb/hg38_gnomad41_genome.txt \\
    --label gnomAD_genome_AF -o out.tsv",
)]
struct TableArgs {
    /// One or more input VCF files — DBs are loaded ONCE and reused for all
    ///
    /// Example: -i s1.vcf -i s2.vcf   or   -i *.vcf   or   -i - (stdin)
    #[arg(short = 'i', long = "input", value_name = "VCF", num_args = 1..)]
    inputs: Vec<PathBuf>,

    /// Gene database (hg38_refGene.txt / hg38_ensGene.txt / hg38_knownGene.txt)
    #[arg(long, value_name = "REFGENE_TXT")]
    gene_db: PathBuf,

    /// mRNA FASTA override — auto-detected from --gene-db path by default
    #[arg(long, value_name = "MRNA_FA")]
    mrna_fa: Option<PathBuf>,

    /// Disable mRNA auto-detection (skip codon-aware classification)
    #[arg(long = "no-mrna")]
    no_mrna: bool,

    /// Distance from exon boundary to call splicing variant (default: 2 bp, same as ANNOVAR)
    #[arg(long = "splicing-threshold", value_name = "BP", default_value = "2")]
    splicing_threshold: u32,

    /// Patient phenotype — adds PHENO_SCORE and PHENO_RANK columns.
    /// Free text symptoms or HPO IDs (comma-separated).
    /// Example: --phenotype "intellectual disability, seizures, hypotonia"
    #[arg(long = "phenotype", value_name = "TERMS")]
    phenotype: Option<String>,

    /// Filter DB file(s) — comma-separated list or repeated flag.
    /// Bare filenames are resolved relative to the --gene-db directory.
    ///
    /// Examples:
    ///   --filter-db hg38_dbnsfp47a.txt,hg38_gnomad41_exome.txt,hg38_clinvar_20260606.txt
    ///   --filter-db hg38_gnomad41_exome.txt --filter-db hg38_clinvar_20260606.txt
    #[arg(long = "filter-db", value_name = "DB", value_delimiter = ',', num_args = 0..)]
    filter_dbs: Vec<String>,

    /// Columns to extract from each filter DB (comma-separated names or 1-based indices).
    /// Repeat in the same order as --filter-db.
    /// Default: single score column (col 6).
    ///
    /// Example: --db-columns gnomad41_exome_AF,gnomad41_exome_AF_afr,gnomad41_exome_AF_eas
    ///          --db-columns CLNSIG,CLNDN,CLNREVSTAT
    ///          --db-columns SIFT_score,Polyphen2_HDIV_score,CADD_phred,REVEL_score
    #[arg(long = "db-columns", value_name = "COLS", num_args = 0..)]
    db_columns: Vec<String>,

    /// Column labels — one per output column across all --filter-db entries.
    /// If omitted, column names from the DB header are used.
    ///
    /// Example: --label gnomAD_AF --label gnomAD_AFR --label CLNSIG --label SIFT
    #[arg(long = "label", value_name = "LABEL", num_args = 0..)]
    labels: Vec<String>,

    /// Output path. For a single input VCF, this is the output file (e.g. -o out.tsv).
    /// For multiple inputs, this is a directory — one <sample>.annotated.tsv per VCF.
    /// Omit to stream to stdout.
    #[arg(short = 'o', long = "out-dir", value_name = "PATH")]
    out_dir: Option<PathBuf>,

    /// Number of parallel threads (0 = all available CPU cores)
    #[arg(short = 't', long, value_name = "N", default_value = "0")]
    threads: usize,

    /// Append original VCF columns as named columns (ID, QUAL, FILTER, INFO, FORMAT, samples) —
    /// VarNova's equivalent of ANNOVAR's Otherinfo columns. On by default.
    #[arg(long = "passthrough", default_value_t = true, action = clap::ArgAction::Set)]
    passthrough: bool,

    /// Directory containing self-contained .vnidx files (built with 'varnova convert').
    /// When set, VarNova reads ONLY from .vnidx — the .txt files are not accessed at all.
    /// RAM drops from 15+ GB to ~500 MB.
    #[arg(long = "cache-dir", value_name = "DIR")]
    cache_dir: Option<PathBuf>,

    /// Analysis mode: germline (default) or somatic.
    ///
    /// germline: standard ACMG-oriented annotation, gnomAD used for BA1/PM2.
    /// somatic:  parses tumor VAF, adds TUMOR_VAF + GERMLINE_FILTER + VICC_TIER columns,
    ///           gnomAD used to flag likely-germline variants (AF > threshold).
    #[arg(long = "mode", value_name = "MODE", default_value = "germline",
          value_parser = ["germline", "somatic"])]
    mode: String,

    /// Tumor sample name or 0-based index in the VCF (somatic mode only).
    /// For single-sample VCFs omit this flag — the only sample is used.
    /// For tumor-normal VCFs specify the tumor column: --tumor-sample TUMOR or --tumor-sample 0
    #[arg(long = "tumor-sample", value_name = "NAME_OR_IDX")]
    tumor_sample: Option<String>,

    /// gnomAD AF threshold above which a variant is flagged as likely germline (somatic mode).
    /// Variants with popmax AF > threshold get GERMLINE_FILTER=GERMLINE_COMMON.
    #[arg(long = "germline-af-threshold", value_name = "FLOAT", default_value = "0.001")]
    germline_af_threshold: f32,

    /// Write separate output files for SNV, SV, and MT variants instead of a
    /// single annotated.tsv.  Outputs:
    ///   <sample>.<assembly>.varnova.snv.tsv
    ///   <sample>.<assembly>.varnova.sv.tsv
    ///   <sample>.<assembly>.varnova.mt.tsv
    /// Requires --out-dir to point to a directory.
    #[arg(long = "split-output", default_value_t = false)]
    split_output: bool,

    /// Genome assembly label embedded in split-output filenames (e.g. hg38, hg19, T2T).
    #[arg(long = "assembly", value_name = "LABEL", default_value = "hg38")]
    assembly: String,

    /// gnomAD gene constraint TSV (plain text, decompressed).
    /// Adds gnomAD_pLI, gnomAD_LOEUF, gnomAD_mis_z, gnomAD_syn_z columns.
    /// Supports both gnomAD v2.1.1 (oe_lof_upper/pLI) and v4.1 (lof.oe_ci.upper/lof.pLI).
    ///
    /// Download: https://gnomad.broadinstitute.org/downloads#v4-constraint
    ///   wget https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv
    #[arg(long = "constraint-db", value_name = "TSV")]
    constraint_db: Option<PathBuf>,

    /// gnomAD-SV population frequency database (VarNova SV TSV format).
    /// Fills gnomAD_SV_AF and gnomAD_SV_POPMAX in the .sv.tsv output.
    /// Requires --split-output. Overlap: 50% reciprocal overlap, same SV type.
    ///
    /// Prepare: python3 scripts/prepare_gnomad_sv.py gnomad.v4.1.sv.sites.vcf.bgz
    #[arg(long = "gnomad-sv-db", value_name = "TSV")]
    gnomad_sv_db: Option<PathBuf>,

    /// DGV (Database of Genomic Variants) population SV database.
    /// Fills DGV_ID and DGV_AF in the .sv.tsv output.
    /// Requires --split-output. Overlap: 50% reciprocal overlap.
    ///
    /// Prepare: python3 scripts/prepare_dgv.py GRCh38_hg38_variants_2020-02-25.txt
    #[arg(long = "dgv-db", value_name = "TSV")]
    dgv_db: Option<PathBuf>,

    /// ClinGen Dosage Sensitivity gene-level database.
    /// Fills ClinGen_HI and ClinGen_TS (scores 0-3) in the .sv.tsv output.
    /// Requires --split-output.
    ///
    /// Download: https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv
    #[arg(long = "clingen-db", value_name = "TSV")]
    clingen_db: Option<PathBuf>,

    // ── MT databases (used only with --split-output) ──────────────────────────

    /// gnomAD mitochondrial VCF converted to MtDb format.
    /// Fills gnomAD_MT_AF and gnomAD_MT_MaxHL in the .mt.tsv output.
    ///
    /// Prepare: python3 scripts/prepare_gnomad_mt.py gnomad.genomes.v3.1.sites.chrM.vcf.bgz
    #[arg(long = "gnomad-mt-db", value_name = "TSV")]
    gnomad_mt_db: Option<PathBuf>,

    /// MITOMAP disease table converted to MtDb format.
    /// Fills MITOMAP_Class and MITOMAP_Disease in the .mt.tsv output.
    ///
    /// Prepare: python3 scripts/prepare_mitomap.py mitomap_disease_mutations.txt
    #[arg(long = "mitomap-db", value_name = "TSV")]
    mitomap_db: Option<PathBuf>,

    /// MitoTip v2 tRNA pathogenicity scores (tRNA positions only).
    /// Fills MitoTip_Score and MitoTip_Pred in the .mt.tsv output.
    ///
    /// Download: https://www.mitomap.org/MITOMAP/MitoTipScores
    /// Prepare: python3 scripts/prepare_mitotip.py mitotip_scores.txt
    #[arg(long = "mitotip-db", value_name = "TSV")]
    mitotip_db: Option<PathBuf>,

    /// PON-mt-tRNA pathogenicity scores (tRNA positions only).
    /// Fills PON_mtRNA_Score and PON_mtRNA_Pred in the .mt.tsv output.
    ///
    /// Download: http://structure.bmc.lu.se/PON-mt-tRNA/download.shtml
    /// Prepare: python3 scripts/prepare_pon_mtrna.py pon_mtrna_all_mutations.txt
    #[arg(long = "pon-mtrna-db", value_name = "TSV")]
    pon_mtrna_db: Option<PathBuf>,

    /// MITOMAP Marker Finder population frequency database.
    /// Fills MITOMAP_Freq_AF, MITOMAP_Freq_AF_L, MITOMAP_Freq_AF_M, MITOMAP_Freq_AF_N.
    /// Frequencies are stratified by haplogroup lineage (L=African, M=Asian, N=Eurasian).
    ///
    /// Prepare: python3 scripts/prepare_mitomap_freq.py humandb/marker_finder.xlsx
    #[arg(long = "mitomap-freq-db", value_name = "TSV")]
    mitomap_freq_db: Option<PathBuf>,

    /// Memory usage mode.
    /// normal (default): keep all database pages resident — maximum throughput.
    /// low: release each chromosome's mmap pages after it is fully annotated.
    ///      Reduces peak RSS from ~56 GB to ~2–4 GB on a cold start. Use on
    ///      machines with <16 GB RAM. Throughput is I/O-bound (~14k var/s cold).
    #[arg(long = "memory-mode", value_name = "MODE", default_value = "normal",
          value_parser = ["normal", "low"])]
    memory_mode: String,
}

// ── Entry point ───────────────────────────────────────────────────────────────

fn main() -> Result<()> {
    let cli = Cli::parse();

    // Auto-load MANE Select if available in standard locations. Glob for
    // any MANE.GRCh38.vX.X.summary.txt instead of hardcoding one version —
    // NCBI revises this file periodically (the previously hardcoded v1.3
    // path silently found nothing once a newer version was downloaded).
    let mane_dirs = [
        std::path::PathBuf::from(std::env::var("HOME").unwrap_or_default()).join("varnova_db"),
        std::path::PathBuf::from("/home/drprabudh/varnova_db"),
    ];
    'outer: for dir in &mane_dirs {
        let Ok(entries) = std::fs::read_dir(dir) else { continue };
        for entry in entries.flatten() {
            let path = entry.path();
            let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            if name.starts_with("MANE.GRCh38.") && name.ends_with(".summary.txt") {
                load_mane_select(&path);
                break 'outer;
            }
        }
    }

    // Auto-load the PVS1 LOF-gene gate the same way — PVS1 ("very strong
    // pathogenic") must never fire just because a variant is a null type;
    // ACMG/AMP requires LOF to be a confirmed disease mechanism for that
    // specific gene. Fail-safe: if this file isn't found, PVS1 simply
    // never fires (load_pvs1_lof_genes's own default), rather than firing
    // unconditionally the way it did before this gate existed.
    'outer2: for dir in &mane_dirs {
        let Ok(entries) = std::fs::read_dir(dir) else { continue };
        for entry in entries.flatten() {
            let path = entry.path();
            let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            if name.starts_with("PVS1_LOF_genes") && name.ends_with(".txt") {
                load_pvs1_lof_genes(&path);
                break 'outer2;
            }
        }
    }

    // Auto-load HGNC gene-symbol aliases — closes the gap where the LOF
    // gate above would otherwise miss a real LOF gene just because it's
    // been renamed since the LOF list was built (e.g. AARS->AARS1,
    // GBA->GBA1). Fail-safe: if not found, alias resolution is simply
    // skipped (exact-symbol-only matching, the previous behavior).
    'outer3: for dir in &mane_dirs {
        let Ok(entries) = std::fs::read_dir(dir) else { continue };
        for entry in entries.flatten() {
            let path = entry.path();
            let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            if name == "hgnc_complete_set.txt" {
                load_gene_aliases(&path);
                break 'outer3;
            }
        }
    }

    // Auto-load the PP2/BP1 gene-level missense-relevance lists — same
    // curated source InterVar uses. Fail-safe: if not found, PP2/BP1
    // simply never fire (no gene-level missense inference is made).
    'outer4: for dir in &mane_dirs {
        let Ok(entries) = std::fs::read_dir(dir) else { continue };
        for entry in entries.flatten() {
            let path = entry.path();
            let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            if name.starts_with("PP2_genes") && name.ends_with(".txt") {
                load_pp2_genes(&path);
                break 'outer4;
            }
        }
    }
    'outer5: for dir in &mane_dirs {
        let Ok(entries) = std::fs::read_dir(dir) else { continue };
        for entry in entries.flatten() {
            let path = entry.path();
            let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            if name.starts_with("BP1_genes") && name.ends_with(".txt") {
                load_bp1_genes(&path);
                break 'outer5;
            }
        }
    }

    // configure logger from -v flags
    let log_level = match cli.verbose {
        0 => "warn",
        1 => "info",
        _ => "debug",
    };
    env_logger::Builder::from_env(
        env_logger::Env::default().default_filter_or(log_level)
    ).init();

    match cli.command {
        Commands::Gene(args)   => run_gene(args),
        Commands::Filter(args) => run_filter(args),
        Commands::Table(args)  => run_table(args),
        Commands::Index(args)    => run_index(args),
        Commands::Convert(args)  => run_convert(args),
        Commands::Download(args) => run_download(args),
        Commands::Examples       => { run_examples(); Ok(()) }
    }
}

// ── Gene annotation run ───────────────────────────────────────────────────────

fn run_gene(args: GeneArgs) -> Result<()> {
    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .ok();
    }

    log::info!("loading gene DB: {}", args.db.display());
    let index = load_refgene(&args.db)?;
    log::info!(
        "index built: {} transcripts across {} chromosomes",
        index.transcript_count(), index.chrom_count()
    );

    // resolve mRNA FASTA (skip if --no-mrna)
    let mrna_db = if args.no_mrna {
        log::info!("codon-aware classification: OFF (--no-mrna)");
        None
    } else {
        match resolve_mrna(&args.db, args.mrna_fa.as_ref()) {
            Some(p) => {
                log::info!("loading mRNA FASTA: {}", p.display());
                let db = MrnaDb::load(&p)?;
                log::info!("codon-aware classification: ON ({} transcripts)", db.len());
                Some(db)
            }
            None => None,
        }
    };

    let stdout = io::stdout();
    let mut writer: Box<dyn Write> = match args.out {
        Some(path) => Box::new(BufWriter::new(
            std::fs::File::create(&path)
                .with_context(|| format!("cannot create output: {}", path.display()))?,
        )),
        None => Box::new(BufWriter::new(stdout.lock())),
    };

    writeln!(writer, "Chr\tStart\tEnd\tRef\tAlt\tFunc.refGene\tGene.refGene\tGeneDetail.refGene\tExonicFunc.refGene\tAAChange.refGene")?;

    let mut vcf = VcfReader::open(&args.input)?;
    let mut count = 0usize;

    while let Some(variant) = vcf.next_variant()? {
        let anno = annotate_gene_thresh(&variant, &index, mrna_db.as_ref(), args.splicing_threshold);
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            anno.variant.chrom, anno.variant.start, anno.variant.end,
            anno.variant.ref_al, anno.variant.alt_al,
            anno.func_str, anno.gene, anno.gene_detail,
            anno.exonic_func, anno.aa_change_full,
        )?;
        count += 1;
        if count % 100_000 == 0 {
            log::info!("processed {count} variants...");
        }
    }

    log::info!("done: annotated {count} variants");
    Ok(())
}

// ── Filter annotation run ─────────────────────────────────────────────────────

fn run_filter(args: FilterArgs) -> Result<()> {
    log::info!("loading filter DB: {}", args.db.display());
    let mut db = DbLookup::open(&args.db)?;

    let stdout = io::stdout();
    let mut writer: Box<dyn Write> = match args.out {
        Some(path) => Box::new(BufWriter::new(
            std::fs::File::create(&path)
                .with_context(|| format!("cannot create output: {}", path.display()))?,
        )),
        None => Box::new(BufWriter::new(stdout.lock())),
    };

    writeln!(writer, "CHROM\tSTART\tEND\tREF\tALT\t{}\tFOUND", args.label)?;

    let mut vcf = VcfReader::open(&args.input)?;
    let mut count = 0usize;

    while let Some(variant) = vcf.next_variant()? {
        let result = annotate_filter(&variant, &db, &[0]);
        let score = result.values.first().map(String::as_str).unwrap_or(".");
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            result.variant.chrom,
            result.variant.start,
            result.variant.end,
            result.variant.ref_al,
            result.variant.alt_al,
            score,
            if result.matched { "YES" } else { "NO" },
        )?;
        count += 1;
        if count % 100_000 == 0 {
            log::info!("processed {count} variants...");
        }
    }

    log::info!("done: {count} variants");
    Ok(())
}

// ── Table (full pipeline) run ─────────────────────────────────────────────────

fn run_table(args: TableArgs) -> Result<()> {
    // ── thread pool ──────────────────────────────────────────────────────────
    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .ok();
    }

    let n_samples = args.inputs.len();

    // ── PARSE PATIENT PHENOTYPE TERMS ────────────────────────────────────────
    let patient_terms: Vec<String> = args.phenotype
        .as_deref()
        .map(|s| s.split(',').map(|t| t.trim().to_lowercase()).collect())
        .unwrap_or_default();
    let has_phenotype = !patient_terms.is_empty();
    if has_phenotype {
        log::info!("patient phenotype: {} terms — PHENO_SCORE + PHENO_RANK columns enabled",
                   patient_terms.len());
    }

    // ── LOAD PHENOTYPE DB (auto-detected, silent if not found) ────────────────
    let phenotype_db = PhenotypeDb::find_db_dir()
        .and_then(|dir| {
            match PhenotypeDb::load(&dir) {
                Ok(db) => {
                    log::info!("phenotype DB: {} genes (GenCC + ClinGen + HPO)", db.len());
                    Some(db)
                }
                Err(e) => { log::debug!("phenotype DB not loaded: {e}"); None }
            }
        });
    if phenotype_db.is_none() {
        log::info!("phenotype DB: not found (run 'bash scripts/download_phenotype_dbs.sh' to enable)");
    }

    // ── LOAD GENE DB ONCE ────────────────────────────────────────────────────
    log::info!("loading gene DB: {}", args.gene_db.display());
    let index = load_refgene(&args.gene_db)?;
    log::info!(
        "gene index ready: {} transcripts, {} chromosomes",
        index.transcript_count(), index.chrom_count()
    );

    // check for outdated DBs (at most once per week, non-blocking)
    if let Some(db_dir) = args.gene_db.parent() {
        check_db_versions(db_dir);
    }

    // ── LOAD gnomAD CONSTRAINT DB (optional gene-level pLI/LOEUF) ───────────
    let constraint_db: Option<ConstraintDb> = match &args.constraint_db {
        Some(path) => {
            log::info!("loading constraint DB: {}", path.display());
            match ConstraintDb::load(path) {
                Ok(db) => {
                    log::info!("constraint DB ready: {} genes (pLI / LOEUF / mis_z / syn_z)", db.len());
                    Some(db)
                }
                Err(e) => { log::warn!("constraint DB skipped: {e}"); None }
            }
        }
        None => None,
    };

    // ── LOAD SV POPULATION DBs (optional, used only in --split-output mode) ──
    fn load_sv_db(path: &std::path::Path, name: &str) -> Option<SvDb> {
        match SvDb::load(path, name) {
            Ok(db) => {
                log::info!("SV DB '{}': {} records", name, db.len());
                Some(db)
            }
            Err(e) => { log::warn!("SV DB '{}' skipped: {e}", name); None }
        }
    }

    let gnomad_sv_db: Option<SvDb> = args.gnomad_sv_db.as_deref()
        .and_then(|p| { log::info!("loading gnomAD-SV DB: {}", p.display()); load_sv_db(p, "gnomad_sv") });
    let dgv_db: Option<SvDb> = args.dgv_db.as_deref()
        .and_then(|p| { log::info!("loading DGV: {}", p.display()); load_sv_db(p, "dgv") });
    let clingen_db: Option<ClingenDb> = match &args.clingen_db {
        Some(path) => {
            log::info!("loading ClinGen dosage DB: {}", path.display());
            match ClingenDb::load(path) {
                Ok(db) => { log::info!("ClinGen DB: {} genes (HI / TS scores)", db.len()); Some(db) }
                Err(e) => { log::warn!("ClinGen DB skipped: {e}"); None }
            }
        }
        None => None,
    };

    // ── LOAD MT DATABASES (optional, used only in --split-output mode) ────────
    fn load_mt_db(path: &std::path::Path, name: &str) -> Option<MtDb> {
        match MtDb::load(path, name) {
            Ok(db) => { log::info!("MT DB '{}': {} variants", name, db.len()); Some(db) }
            Err(e) => { log::warn!("MT DB '{}' skipped: {e}", name); None }
        }
    }

    let gnomad_mt_db: Option<MtDb> = args.gnomad_mt_db.as_deref()
        .and_then(|p| { log::info!("loading gnomAD-MT: {}", p.display()); load_mt_db(p, "gnomad_mt") });
    let mitomap_db: Option<MtDb> = args.mitomap_db.as_deref()
        .and_then(|p| { log::info!("loading MITOMAP: {}", p.display()); load_mt_db(p, "mitomap") });
    let mitomap_freq_db: Option<MtDb> = args.mitomap_freq_db.as_deref()
        .and_then(|p| { log::info!("loading MITOMAP-Freq: {}", p.display()); load_mt_db(p, "mitomap_freq") });
    let mitotip_db: Option<MtDb> = args.mitotip_db.as_deref()
        .and_then(|p| { log::info!("loading MitoTip: {}", p.display()); load_mt_db(p, "mitotip") });
    let pon_mtrna_db: Option<MtDb> = args.pon_mtrna_db.as_deref()
        .and_then(|p| { log::info!("loading PON-mt-tRNA: {}", p.display()); load_mt_db(p, "pon_mtrna") });

    // ── LOAD PS1/PM5 codon-position-keyed reference (gated on `index`) ──────
    // Needs the just-built GenomeIndex to resolve each reference row's
    // genomic position to its gene — done once here, not per-variant.
    for dir in ["varnova_db".to_string(), "/home/drprabudh/varnova_db".to_string()]
        .into_iter()
        .map(|d| if d.starts_with('/') { std::path::PathBuf::from(d) }
                 else { std::path::PathBuf::from(std::env::var("HOME").unwrap_or_default()).join(d) })
    {
        let Ok(entries) = std::fs::read_dir(&dir) else { continue };
        let mut found = false;
        for entry in entries.flatten() {
            let path = entry.path();
            let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            if name.starts_with("PS1_AA_change_patho") && name.ends_with(".txt") {
                load_ps1_pm5_db(&path, &index);
                found = true;
                break;
            }
        }
        if found { break; }
    }

    // ── LOAD mRNA DB ONCE (skip if --no-mrna) ────────────────────────────────
    let mrna_db = if args.no_mrna {
        log::info!("codon-aware classification: OFF (--no-mrna)");
        None
    } else {
        match resolve_mrna(&args.gene_db, args.mrna_fa.as_ref()) {
            Some(p) => {
                log::info!("loading mRNA FASTA: {}", p.display());
                let db = MrnaDb::load(&p)?;
                log::info!("codon-aware classification: ON ({} transcripts)", db.len());
                Some(db)
            }
            None => None,
        }
    };

    // ── RESOLVE FILTER DB PATHS ───────────────────────────────────────────────
    // Comma-separated entries are split; bare filenames resolved next to gene DB
    let db_dir = args.gene_db
        .parent()
        .unwrap_or_else(|| std::path::Path::new("."));

    let filter_paths = resolve_db_paths(&args.filter_dbs, db_dir)?;

    // ── LOAD ALL FILTER DBs ONCE ─────────────────────────────────────────────
    log::info!("loading {} filter DB(s) — this happens once for all {} samples...",
        filter_paths.len(), n_samples);

    let cache_dir = args.cache_dir.as_deref();

    let dbs: Vec<DbLookup> = filter_paths
        .iter()
        .map(|p| {
            log::info!("  indexing: {}", p.file_name().unwrap_or_default().to_string_lossy());
            let db = DbLookup::open_with_cache(p, cache_dir);
            log::info!("  done: {}", p.file_name().unwrap_or_default().to_string_lossy());
            db
        })
        .collect::<Result<_>>()?;

    // For small VCF inputs the default OS readahead cascades the entire DB
    // into page cache (50 GB for 89K variants) even though only a few hundred
    // MB of data pages are actually needed. Disabling readahead (MADV_RANDOM)
    // on the data section caps RAM at ~3–4 GB with no speed penalty for small
    // inputs (≈360K page faults vs 186M for 28M variants where this is skipped).
    // Threshold: 200 MB VCF ≈ 1M variants.
    {
        let vcf_bytes = std::fs::metadata(&args.inputs[0])
            .map(|m| m.len())
            .unwrap_or(u64::MAX);
        if vcf_bytes < 200 * 1024 * 1024 {
            log::debug!("small input ({} MB) — disabling DB readahead to cap RAM",
                vcf_bytes / 1_048_576);
            for db in &dbs {
                db.hint_random_access();
            }
        }
    }

    // ── resolve column specs per DB ──────────────────────────────────────────
    // col_specs[i] = Vec<(col_name, source_idx)>
    // Default when --db-columns is omitted: ALL columns from the DB (score + all extra)
    // Override with --db-columns to select specific columns by name or number
    let col_specs: Vec<Vec<(String, usize)>> = dbs
        .iter()
        .enumerate()
        .map(|(i, db)| {
            let spec = args.db_columns.get(i).map(String::as_str).unwrap_or("");
            if spec.is_empty() {
                // default: all columns — score (idx 0) + every extra column
                // determine count from headers (headers[5] = score, headers[6..] = extra)
                let n_extra = if db.headers.len() > 5 { db.headers.len() - 5 } else { 1 };
                (0..n_extra)
                    .map(|idx| {
                        // label from DB header or fallback "col_N"
                        let name = db.headers
                            .get(idx + 5)  // headers[5]=score, headers[6]=extra[0]…
                            .cloned()
                            .unwrap_or_else(|| format!("col_{}", idx + 6));
                        (name, idx)
                    })
                    .collect()
            } else {
                db.resolve_columns(spec)
            }
        })
        .collect();

    // ── build output header from --label overrides or DB column names ─────────
    // --label applies to the whole DB block (all its columns get that prefix)
    // If no --label for a DB, column names come directly from the DB header
    let mut all_col_labels: Vec<String> = Vec::new();
    for (i, specs) in col_specs.iter().enumerate() {
        let user_label = args.labels.get(i).cloned();
        for (col_name, _) in specs.iter() {
            let label = match &user_label {
                // if user gave a label AND there's only one column → use it directly
                Some(base) if specs.len() == 1 => base.clone(),
                // if user gave a label AND multiple columns → use the DB's own column
                // names as-is (e.g. dbNSFP's SIFT_score, Polyphen2_HDIV_score, ...)
                Some(_) => col_name.clone(),
                // no label override → use the column name from the DB header
                None => col_name.clone(),
            };
            all_col_labels.push(label);
        }
    }

    log::info!("all DBs loaded — now annotating {} sample(s)", n_samples);

    // ── somatic mode setup ────────────────────────────────────────────────────
    let somatic_mode = args.mode == "somatic";
    let germline_af_threshold = args.germline_af_threshold;
    let tumor_sample_arg = args.tumor_sample.clone();

    // Find which filter DB is the population frequency source (gnomAD-like).
    // Used in somatic mode to compute GERMLINE_FILTER.
    // Detection: path contains "gnomad", "1000g", "topmed", or "alfa" (case-insensitive).
    let gnomad_db_idx: Option<usize> = filter_paths.iter().position(|p| {
        let name = p.file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("")
            .to_lowercase();
        name.contains("gnomad") || name.contains("gnomad")
            || name.contains("1000g") || name.contains("topmed") || name.contains("alfa")
    });
    // Column offset in the flat db_values Vec where gnomAD's first column sits
    let gnomad_col_offset: Option<usize> = gnomad_db_idx.map(|gi| {
        col_specs[..gi].iter().map(|s| s.len()).sum()
    });

    // ── ACMG classification column detection (germline mode) ─────────────────
    // ClinVar significance: score column (col 0) of the clinvar DB.
    let clinvar_col_offset: Option<usize> = filter_paths.iter().position(|p| {
        p.file_name().and_then(|n| n.to_str()).unwrap_or("").to_lowercase().contains("clinvar")
    }).map(|gi| col_specs[..gi].iter().map(|s| s.len()).sum());

    // dbNSFP computational predictors: locate by column name within the dbNSFP DB block.
    let dbnsfp_offsets: Option<[Option<usize>; 5]> = filter_paths.iter().position(|p| {
        p.file_name().and_then(|n| n.to_str()).unwrap_or("").to_lowercase().contains("dbnsfp")
    }).map(|gi| {
        let base: usize = col_specs[..gi].iter().map(|s| s.len()).sum();
        let specs = &col_specs[gi];
        let find = |name: &str| specs.iter().position(|(n, _)| n == name).map(|p| base + p);
        [
            find("SIFT_score"),
            find("Polyphen2_HDIV_score"),
            find("CADD_phred"),
            find("REVEL_score"),
            find("AlphaMissense_score"),
        ]
    });

    // SpliceAI — col 0 = max_delta (max of DS_AG/AL/DG/DL).
    // Auto-detected by "spliceai" in the db filename.
    let spliceai_col_offset: Option<usize> = filter_paths.iter().position(|p| {
        p.file_name().and_then(|n| n.to_str()).unwrap_or("").to_lowercase().contains("spliceai")
    }).map(|gi| col_specs[..gi].iter().map(|s| s.len()).sum::<usize>());

    // EVE — col 0 = missense pathogenicity score (0–1).
    // Auto-detected by "eve" preceded or followed by "_" or start-of-name.
    let eve_col_offset: Option<usize> = filter_paths.iter().position(|p| {
        let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("").to_lowercase();
        name.contains("_eve") || name.starts_with("eve_") || name == "eve.txt"
            || name.contains("hg38_eve") || name.contains("hg19_eve")
    }).map(|gi| col_specs[..gi].iter().map(|s| s.len()).sum::<usize>());

    // COSMIC — col 0 = variant occurrence count (for VICC tier upgrade).
    let cosmic_col_offset: Option<usize> = filter_paths.iter().position(|p| {
        p.file_name().and_then(|n| n.to_str()).unwrap_or("").to_lowercase().contains("cosmic")
    }).map(|gi| col_specs[..gi].iter().map(|s| s.len()).sum::<usize>());

    // CIViC — col 0 = evidence level as integer (1=A, 2=B, …, 5=E).
    let civic_col_offset: Option<usize> = filter_paths.iter().position(|p| {
        p.file_name().and_then(|n| n.to_str()).unwrap_or("").to_lowercase().contains("civic")
    }).map(|gi| col_specs[..gi].iter().map(|s| s.len()).sum::<usize>());

    if somatic_mode {
        log::info!(
            "mode: SOMATIC | germline-AF-threshold: {} | tumor sample: {}",
            germline_af_threshold,
            tumor_sample_arg.as_deref().unwrap_or("first")
        );
        if gnomad_db_idx.is_none() {
            log::warn!(
                "somatic mode: no gnomAD-like DB detected — GERMLINE_FILTER will always be '.'.\n\
                 Add --filter-db gnomad41_exome.txt for germline contamination filtering."
            );
        }
    }

    // ── build base header ─────────────────────────────────────────────────────
    let db_headers = all_col_labels.join("\t");
    let constraint_header = if constraint_db.is_some() {
        format!("\t{}", constraint_tsv_header())
    } else { String::new() };
    let pheno_header = if phenotype_db.is_some() {
        if has_phenotype {
            "\tGenCC_Classification\tClinGen_Validity\tOMIM_Inheritance\tOMIM_Gene_MIM\tHPO_Disease_Count\tDisease_Names\tPanelApp_Panels\tPHENO_SCORE"
        } else {
            "\tGenCC_Classification\tClinGen_Validity\tOMIM_Inheritance\tOMIM_Gene_MIM\tHPO_Disease_Count\tDisease_Names\tPanelApp_Panels"
        }
    } else { "" };

    // Somatic mode appends three extra columns after phenotype
    let somatic_header = if somatic_mode {
        "\tTUMOR_VAF\tGERMLINE_FILTER\tVICC_TIER"
    } else { "" };

    // ACMG/AMP 2015 classification — on by default in germline mode
    let acmg_header = if !somatic_mode {
        "\tACMG_Classification\tACMG_Evidence"
    } else { "" };

    let base_header = format!(
        "Chr\tStart\tEnd\tRef\tAlt\tFunc.refGene\tGene.refGene\tGeneDetail.refGene\tExonicFunc.refGene\tAAChange.refGene\t{db_headers}{constraint_header}{pheno_header}{somatic_header}{acmg_header}"
    );
    // passthrough header resolved per-VCF file (sample names differ); built in loop below
    let passthrough = args.passthrough;

    // ── output directory ─────────────────────────────────────────────────────
    // If -o is a file path (has extension, or single input), use it directly.
    // If -o is a directory path (no extension, or multiple inputs), create dir.
    let out_is_file = args.out_dir.as_ref().map(|p| {
        // treat as file if: single input AND path has an extension AND not an existing dir
        n_samples == 1 && p.extension().is_some() && !p.is_dir()
    }).unwrap_or(false);

    if let Some(ref d) = args.out_dir {
        if !out_is_file {
            std::fs::create_dir_all(d)
                .with_context(|| format!("cannot create output dir: {}", d.display()))?;
        }
    }

    // ── ANNOTATE EACH SAMPLE ─────────────────────────────────────────────────
    // DBs use RwLock cache — per-variant DB queries run in parallel via par_iter
    for (idx, vcf_path) in args.inputs.iter().enumerate() {
        let sample = vcf_path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("sample");

        log::info!("[{}/{}] annotating: {}", idx + 1, n_samples, sample);

        let mut vcf = VcfReader::open(vcf_path)?;
        if somatic_mode {
            vcf.enable_vaf_parsing(tumor_sample_arg.as_deref());
        }
        if args.split_output {
            vcf.enable_sv_parsing();
        }

        // build full header — base + optional passthrough columns (named from VCF #CHROM line)
        let full_header = if passthrough && !vcf.passthrough_headers.is_empty() {
            format!("{}\t{}", base_header, vcf.passthrough_headers.join("\t"))
        } else {
            base_header.clone()
        };

        // ── Open writers ──────────────────────────────────────────────────────
        // split-output: three separate TSVs (snv / sv / mt)
        // legacy mode:  single annotated.tsv (unchanged behaviour)
        let (mut snv_writer, mut sv_writer, mut mt_writer): (
            Box<dyn Write>,
            Box<dyn Write>,
            Box<dyn Write>,
        ) = if args.split_output {
            let dir = args.out_dir.as_ref()
                .context("--out-dir is required when --split-output is active")?;
            std::fs::create_dir_all(dir)
                .with_context(|| format!("cannot create output dir: {}", dir.display()))?;
            let asm = &args.assembly;
            let snv_path = dir.join(format!("{sample}.{asm}.varnova.snv.tsv"));
            let sv_path  = dir.join(format!("{sample}.{asm}.varnova.sv.tsv"));
            let mt_path  = dir.join(format!("{sample}.{asm}.varnova.mt.tsv"));
            log::info!("  split-output → {}", snv_path.display());
            (
                Box::new(BufWriter::new(std::fs::File::create(&snv_path)
                    .with_context(|| format!("cannot create: {}", snv_path.display()))?)),
                Box::new(BufWriter::new(std::fs::File::create(&sv_path)
                    .with_context(|| format!("cannot create: {}", sv_path.display()))?)),
                Box::new(BufWriter::new(std::fs::File::create(&mt_path)
                    .with_context(|| format!("cannot create: {}", mt_path.display()))?)),
            )
        } else {
            // Legacy single-writer mode — sv/mt writers are /dev/null sinks
            let legacy: Box<dyn Write> = match &args.out_dir {
                Some(path) => {
                    let out_path = if out_is_file {
                        path.clone()
                    } else {
                        path.join(format!("{sample}.annotated.tsv"))
                    };
                    Box::new(BufWriter::new(
                        std::fs::File::create(&out_path)
                            .with_context(|| format!("cannot create: {}", out_path.display()))?,
                    ))
                }
                None => Box::new(BufWriter::new(io::stdout().lock())),
            };
            (legacy, Box::new(io::sink()), Box::new(io::sink()))
        };

        // Write headers
        writeln!(snv_writer, "{full_header}")?;
        if args.split_output {
            writeln!(sv_writer,  "{}", sv_tsv_header())?;
            writeln!(mt_writer,  "{}", mt_tsv_header(&full_header))?;
        }

        let mut count = 0usize;
        let mut sv_count  = 0usize;
        let mut mt_count  = 0usize;
        let mut run_stats = RunStats::default();
        let start_time = Instant::now();
        // Batch the VCF read and parallelize ACROSS VARIANTS instead of across
        // the (small, fixed) filter-DB list. The old per-variant par_iter()
        // over `dbs` only ever fanned out to num_filter_dbs threads (3 in a
        // typical config) — extra rayon threads beyond that just added
        // scheduling overhead without finding more real parallel work
        // (root-caused this session via phase-timestamped diagnostic runs:
        // CPU time ballooned 16s→525s while wall time got *worse* at 48
        // threads). Each variant's own gene+filter-DB+pheno+ACMG work is now
        // fully sequential within its own rayon task; the parallelism comes
        // from running thousands of those tasks concurrently instead. Order
        // is preserved because `par_iter().map().collect()` on a Vec is an
        // indexed (order-preserving) collect, not first-come-first-served.
        const BATCH_SIZE: usize = 50_000;
        let mut batch: Vec<varnova_core::types::Variant> = Vec::with_capacity(BATCH_SIZE);
        let low_memory = args.memory_mode == "low";
        let mut last_chrom = String::new();
        loop {
            batch.clear();
            while batch.len() < BATCH_SIZE {
                match vcf.next_variant()? {
                    Some(v) => batch.push(v),
                    None => break,
                }
            }
            if batch.is_empty() {
                break;
            }
            let batch_len = batch.len();

            // --memory-mode=low: release completed chromosome pages from all filter DBs.
            // Keeps peak RSS at ~2-4 GB (cold start) instead of ~56 GB.
            // Default (normal) keeps pages warm for maximum throughput.
            if low_memory {
                let batch_first_chrom = batch[0].chrom.as_str();
                if !last_chrom.is_empty() && batch_first_chrom != last_chrom.as_str() {
                    for db in &dbs {
                        db.evict_chrom(&last_chrom);
                    }
                    log::debug!("evicted chrom {} pages from {} filter DBs", last_chrom, dbs.len());
                }
            }

            // Dispatch: each variant goes to SNV, SV, or MT engine based on class.
            // In legacy mode all variants are SNV-path (SVs still skipped by vcf.rs).
            let results: Vec<(VariantClass, String)> = batch.par_iter().map(|variant| {
                match variant.variant_class() {
                    VariantClass::Sv => {
                        let anno = annotate_sv(
                            variant, &index,
                            gnomad_sv_db.as_ref(),
                            dgv_db.as_ref(),
                            clingen_db.as_ref(),
                        );
                        (VariantClass::Sv, sv_to_tsv_line(variant, &anno))
                    }
                    VariantClass::Mitochondrial => {
                        // annotate_one_variant runs the full SNV pipeline (gene + DBs + ACMG).
                        // We re-run annotate_gene_thresh separately to get the Annotation struct
                        // for annotate_mt. This is a minor duplication acceptable for Phase 1;
                        // Phase 6 refactor will unify them by returning (Annotation, String).
                        let snv_line = annotate_one_variant(
                            variant, &index, mrna_db.as_ref(), args.splicing_threshold,
                            &dbs, &col_specs, constraint_db.as_ref(),
                            phenotype_db.as_ref(), has_phenotype, &patient_terms,
                            passthrough, somatic_mode, gnomad_col_offset, germline_af_threshold,
                            clinvar_col_offset, &dbnsfp_offsets,
                            spliceai_col_offset, eve_col_offset,
                            cosmic_col_offset, civic_col_offset,
                        );
                        let gene_anno = annotate_gene_thresh(
                            variant, &index, mrna_db.as_ref(), args.splicing_threshold,
                        );
                        let mt_dbs = MtDbs {
                            gnomad_mt:    gnomad_mt_db.as_ref(),
                            mitomap:      mitomap_db.as_ref(),
                            mitomap_freq: mitomap_freq_db.as_ref(),
                            mitotip:      mitotip_db.as_ref(),
                            pon_mtrna:    pon_mtrna_db.as_ref(),
                        };
                        let mt_anno = annotate_mt(variant, gene_anno, &mt_dbs);
                        let mt_line = mt_to_tsv_line(&snv_line, &mt_anno);
                        (VariantClass::Mitochondrial, mt_line)
                    }
                    VariantClass::Snv => {
                        (VariantClass::Snv, annotate_one_variant(
                            variant, &index, mrna_db.as_ref(), args.splicing_threshold,
                            &dbs, &col_specs, constraint_db.as_ref(),
                            phenotype_db.as_ref(), has_phenotype, &patient_terms,
                            passthrough, somatic_mode, gnomad_col_offset, germline_af_threshold,
                            clinvar_col_offset, &dbnsfp_offsets,
                            spliceai_col_offset, eve_col_offset,
                            cosmic_col_offset, civic_col_offset,
                        ))
                    }
                }
            }).collect();

            for (class, line) in &results {
                match class {
                    VariantClass::Snv => {
                        writeln!(snv_writer, "{line}")?;
                        count += 1;
                        run_stats.accumulate_snv(line, somatic_mode, gnomad_col_offset, clinvar_col_offset);
                    }
                    VariantClass::Sv => {
                        writeln!(sv_writer, "{line}")?;
                        sv_count += 1;
                        run_stats.accumulate_sv(line);
                    }
                    VariantClass::Mitochondrial => {
                        writeln!(mt_writer, "{line}")?;
                        mt_count += 1;
                        run_stats.accumulate_mt(line);
                    }
                }
            }

            let total = count + sv_count + mt_count;
            log::info!("  [{}/{}] {} variants processed (snv={} sv={} mt={})...",
                       idx + 1, n_samples, total, count, sv_count, mt_count);

            if let Some(last_v) = batch.last() {
                last_chrom.clear();
                last_chrom.push_str(&last_v.chrom);
            }

            if batch_len < BATCH_SIZE {
                break; // EOF reached mid-batch
            }
        }

        if args.split_output {
            log::info!("[{}/{}] done: snv={} sv={} mt={}", idx + 1, n_samples, count, sv_count, mt_count);
            let elapsed = start_time.elapsed().as_secs_f64();
            let report_dir = args.out_dir.as_ref().unwrap();
            let asm = &args.assembly;
            let json_path = report_dir.join(format!("{sample}.{asm}.varnova.summary.json"));
            let txt_path  = report_dir.join(format!("{sample}.{asm}.varnova.statistics.txt"));
            let html_path = report_dir.join(format!("{sample}.{asm}.varnova.report.html"));
            if let Err(e) = run_stats.write_json(&json_path, sample, asm, elapsed, somatic_mode) {
                log::warn!("Could not write summary JSON: {e}");
            }
            if let Err(e) = run_stats.write_txt(&txt_path, sample, asm, elapsed, somatic_mode) {
                log::warn!("Could not write statistics TXT: {e}");
            }
            if let Err(e) = run_stats.write_html(&html_path, sample, asm, elapsed, somatic_mode) {
                log::warn!("Could not write HTML report: {e}");
            }
        } else {
            let out_label = match &args.out_dir {
                Some(p) if out_is_file => p.display().to_string(),
                Some(p) => p.join(format!("{sample}.annotated.tsv")).display().to_string(),
                None => "stdout".to_string(),
            };
            log::info!("[{}/{}] done: {} variants → {}", idx + 1, n_samples, count, out_label);
        }
    }

    log::info!("all {} samples complete", n_samples);
    Ok(())
}

/// Annotate a single variant end-to-end (gene + filter-DBs + constraint +
/// phenotype + somatic/ACMG columns) and return the formatted output line,
/// with no trailing newline. Pulled out of `run_table`'s loop so it can run
/// as one rayon task per variant — see the batching loop above for why.
#[allow(clippy::too_many_arguments)]
fn annotate_one_variant(
    variant: &varnova_core::types::Variant,
    index: &varnova_core::GenomeIndex,
    mrna_db: Option<&MrnaDb>,
    splicing_threshold: u32,
    dbs: &[DbLookup],
    col_specs: &[Vec<(String, usize)>],
    constraint_db: Option<&ConstraintDb>,
    phenotype_db: Option<&PhenotypeDb>,
    has_phenotype: bool,
    patient_terms: &[String],
    passthrough: bool,
    somatic_mode: bool,
    gnomad_col_offset: Option<usize>,
    germline_af_threshold: f32,
    clinvar_col_offset: Option<usize>,
    dbnsfp_offsets: &Option<[Option<usize>; 5]>,
    spliceai_col_offset: Option<usize>,
    eve_col_offset: Option<usize>,
    cosmic_col_offset: Option<usize>,
    civic_col_offset: Option<usize>,
) -> String {
    let anno = annotate_gene_thresh(variant, index, mrna_db, splicing_threshold);

    // Sequential across the (small, fixed) filter-DB list — parallelism now
    // comes from the outer per-variant rayon fan-out instead.
    let db_values: Vec<String> = dbs.iter()
        .zip(col_specs.iter())
        .flat_map(|(db, specs)| {
            let idxs: Vec<usize> = specs.iter().map(|&(_, i)| i).collect();
            annotate_filter(variant, db, &idxs).values
        })
        .collect();

    let passthrough_str = if passthrough {
        variant.vcf_original.as_deref().unwrap_or(".")
    } else {
        ""
    };

    // gene constraint columns (pLI / LOEUF / mis_z / syn_z) — gene-level lookup
    let constraint_cols = if constraint_db.is_some() {
        format!("\t{}", constraint_columns(constraint_db, &anno.gene))
    } else {
        String::new()
    };

    // phenotype columns — appended automatically when DB is loaded
    let pheno_cols = if let Some(pdb) = phenotype_db {
        let c = gene_disease_columns(Some(pdb), &anno.gene);
        if has_phenotype {
            let score = phenotype_score(pdb, &anno.gene, patient_terms);
            format!("\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}",
                    c[0],c[1],c[2],c[3],c[4],c[5],c[6], score)
        } else {
            format!("\t{}\t{}\t{}\t{}\t{}\t{}\t{}", c[0],c[1],c[2],c[3],c[4],c[5],c[6])
        }
    } else { String::new() };

    // ── somatic extra columns ─────────────────────────────────────────
    let somatic_cols = if somatic_mode {
        let vaf_str = variant.tumor_vaf
            .map(|v| format!("{:.4}", v))
            .unwrap_or_else(|| ".".to_string());

        // GERMLINE_FILTER: classify variant using population AF from gnomAD-like DB
        let germline_filter = gnomad_col_offset
            .and_then(|off| db_values.get(off))
            .and_then(|v| v.parse::<f32>().ok())
            .map(|af| {
                if af >= germline_af_threshold * 10.0 {
                    "GERMLINE_COMMON"   // strong evidence: AF > 10× threshold
                } else if af >= germline_af_threshold {
                    "GERMLINE_RARE"     // caution: rare germline variant possible
                } else {
                    "PASS"              // below threshold — not flagged as germline
                }
            })
            .unwrap_or(".");            // no gnomAD DB loaded or variant absent

        // VICC_TIER: AMP/ASCO/CAP 2017 somatic significance tier
        // Tier IV: germline contamination or artifact
        // Tier III: coding somatic, no curated evidence
        // Tier II: coding somatic with curated evidence (CIViC evidence A/B, or
        //          COSMIC ≥5 occurrences)
        // Tier I: coding somatic with strong concordant curated evidence (both
        //         CIViC level A/B AND COSMIC ≥10 occurrences)

        // CIViC: col 0 = numeric evidence level (1=A strongest, 5=E weakest)
        let civic_level: Option<u32> = civic_col_offset
            .and_then(|off| db_values.get(off))
            .and_then(|v| v.parse().ok());
        // COSMIC: col 0 = occurrence count
        let cosmic_count: Option<u32> = cosmic_col_offset
            .and_then(|off| db_values.get(off))
            .and_then(|v| v.parse().ok());

        let has_civic_ab  = civic_level.map_or(false, |l| l <= 2);   // level A=1 or B=2
        let has_civic_any = civic_level.map_or(false, |l| l >= 1);
        let has_cosmic_strong = cosmic_count.map_or(false, |c| c >= 10);
        let has_cosmic_any    = cosmic_count.map_or(false, |c| c >= 5);

        let vicc_tier = if germline_filter == "GERMLINE_COMMON" {
            "TIER_IV"
        } else if variant.tumor_vaf.map_or(false, |v| v < 0.02) {
            "TIER_IV"
        } else {
            match anno.func {
                varnova_core::types::FuncClass::FrameshiftInsertion
                | varnova_core::types::FuncClass::FrameshiftDeletion
                | varnova_core::types::FuncClass::StopGain
                | varnova_core::types::FuncClass::StopLoss
                | varnova_core::types::FuncClass::StartLoss
                | varnova_core::types::FuncClass::NonsynonymousSNV
                | varnova_core::types::FuncClass::NonframeshiftInsertion
                | varnova_core::types::FuncClass::NonframeshiftDeletion
                | varnova_core::types::FuncClass::NonframeshiftBlockSubstitution
                | varnova_core::types::FuncClass::SplicingVariant => {
                    if has_civic_ab && has_cosmic_strong {
                        "TIER_I"
                    } else if has_civic_any || has_cosmic_any {
                        "TIER_II"
                    } else {
                        "TIER_III"
                    }
                }
                _ => "TIER_IV",
            }
        };

        format!("\t{vaf_str}\t{germline_filter}\t{vicc_tier}")
    } else {
        String::new()
    };

    // ── ACMG/AMP 2015 classification (germline mode, on by default) ───
    let acmg_cols = if !somatic_mode {
        let gnomad_af = gnomad_col_offset
            .and_then(|off| db_values.get(off))
            .and_then(|v| parse_first_score(v));
        let gnomad_loaded = gnomad_col_offset.is_some();
        let clinvar_sig = clinvar_col_offset
            .and_then(|off| db_values.get(off))
            .map(|s| s.as_str())
            .filter(|s| *s != ".");
        let (sift, polyphen, cadd, revel, alpha) = match dbnsfp_offsets {
            Some(offs) => {
                let get = |o: &Option<usize>| o.and_then(|i| db_values.get(i))
                    .and_then(|v| parse_first_score(v));
                (get(&offs[0]), get(&offs[1]), get(&offs[2]), get(&offs[3]), get(&offs[4]))
            }
            None => (None, None, None, None, None),
        };

        let spliceai = spliceai_col_offset
            .and_then(|off| db_values.get(off))
            .and_then(|v| parse_first_score(v));
        let eve = eve_col_offset
            .and_then(|off| db_values.get(off))
            .and_then(|v| parse_first_score(v));

        let constraint = constraint_db.and_then(|db| db.constraint_for(&anno.gene));
        let result = classify_acmg(&anno, constraint, gnomad_af, gnomad_loaded, clinvar_sig,
            sift, polyphen, cadd, revel, alpha, spliceai, eve);
        let evidence = if result.criteria.is_empty() {
            ".".to_string()
        } else {
            result.criteria.join(",")
        };
        format!("\t{}\t{}", result.classification.as_str(), evidence)
    } else {
        String::new()
    };

    if passthrough && !passthrough_str.is_empty() {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}{}{}{}\t{}",
            anno.variant.chrom, anno.variant.start, anno.variant.end,
            anno.variant.ref_al, anno.variant.alt_al,
            anno.func_str, anno.gene, anno.gene_detail,
            anno.exonic_func, anno.aa_change_full,
            db_values.join("\t"), constraint_cols, pheno_cols, somatic_cols, acmg_cols,
            passthrough_str,
        )
    } else {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}{}{}{}",
            anno.variant.chrom, anno.variant.start, anno.variant.end,
            anno.variant.ref_al, anno.variant.alt_al,
            anno.func_str, anno.gene, anno.gene_detail,
            anno.exonic_func, anno.aa_change_full,
            db_values.join("\t"), constraint_cols, pheno_cols, somatic_cols, acmg_cols,
        )
    }
}

// ── Index subcommand ──────────────────────────────────────────────────────────

#[derive(Parser)]
#[command(
    about = "Build binary index (.vnidx) to eliminate RAM usage for filter databases",
    long_about = "\
Converts ANNOVAR .idx files to VarNova binary indexes (.vnidx).

After building, VarNova automatically uses .vnidx instead of loading
the .idx into RAM. RAM drops from 15+ GB to ~500 MB regardless of
how many databases are used.

The .vnidx file is placed alongside the database (.txt) file.
Build once, use forever — only rebuild when the database is updated.

EXAMPLES:
  # Index a single database
  varnova index humandb/hg38_dbnsfp47a.txt

  # Index all databases in a directory
  varnova index --all humandb/

  # Check which databases need indexing
  varnova index --check humandb/",
)]
struct IndexArgs {
    /// Database .txt files to index (space-separated or wildcard)
    #[arg(value_name = "DB_TXT", num_args = 0..)]
    files: Vec<PathBuf>,

    /// Index all .txt files in a directory that have an .idx sidecar
    #[arg(long, value_name = "DIR")]
    all: Option<PathBuf>,

    /// Show which databases lack .vnidx (no files are modified)
    #[arg(long)]
    check: bool,
}

fn run_index(args: IndexArgs) -> Result<()> {
    // resolve file list — works for --all, --check <dir>, or explicit files
    let scan_dir = args.all.clone().or_else(|| {
        // if --check was given a directory as a positional arg, scan it
        if args.check && args.files.len() == 1 && args.files[0].is_dir() {
            Some(args.files[0].clone())
        } else {
            None
        }
    });

    let files: Vec<PathBuf> = if let Some(dir) = scan_dir {
        std::fs::read_dir(&dir)?
            .flatten()
            .map(|e| e.path())
            .filter(|p| {
                p.extension().map(|e| e == "txt").unwrap_or(false)
                    && p.with_file_name(format!(
                        "{}.idx",
                        p.file_name().unwrap().to_str().unwrap()
                    )).exists()
            })
            .collect()
    } else {
        args.files.clone()
    };

    if files.is_empty() {
        println!("No .txt database files specified. Use --all <dir> or list files.");
        return Ok(());
    }

    for db_path in &files {
        let name = db_path.file_name().unwrap().to_str().unwrap();
        let idx_path   = db_path.with_file_name(format!("{name}.idx"));
        let vnidx_path = db_path.with_file_name(format!("{name}.vnidx"));

        if args.check {
            if vnidx_path.exists() {
                let mb = vnidx_path.metadata().map(|m| m.len() as f64/1_048_576.0).unwrap_or(0.0);
                println!("  OK      {name}  ({:.1} MB .vnidx)", mb);
            } else if idx_path.exists() {
                println!("  MISSING {name}  → run: varnova index {}", db_path.display());
            } else {
                println!("  NO IDX  {name}  (no .idx to convert)");
            }
            continue;
        }

        if !idx_path.exists() {
            log::warn!("no .idx for {name} — skipping");
            continue;
        }

        if vnidx_path.exists() {
            println!("  skip    {name} (.vnidx already exists)");
            continue;
        }

        print!("  building {name}.vnidx ... ");
        let t0 = std::time::Instant::now();
        build_from_annovar_idx(&idx_path, &vnidx_path)
            .with_context(|| format!("failed to build index for {name}"))?;
        let mb = vnidx_path.metadata().map(|m| m.len() as f64/1_048_576.0).unwrap_or(0.0);
        println!("done  ({:.1} MB, {:.1}s)", mb, t0.elapsed().as_secs_f32());
    }

    if !args.check {
        println!("\nAll indexes built. VarNova will now use .vnidx automatically.");
        println!("Re-run 'varnova index --check <dir>' to verify.");
    }
    Ok(())
}

// ── Convert subcommand ────────────────────────────────────────────────────────

#[derive(Parser)]
#[command(
    about = "Convert a .txt DB to self-contained .vnidx — .txt NOT needed at runtime",
    long_about = "\
Reads a plain ANNOVAR .txt database and its .idx sidecar and produces
a self-contained .vnidx file that embeds both the index AND the data.

After conversion, VarNova reads ONLY the .vnidx file. The .txt is
never accessed at runtime. RAM drops from 15+ GB to ~500 MB.

The .vnidx is stored in --out-dir (default: current directory).
Use --cache-dir in 'varnova table' to point to that directory.

EXAMPLE:
  # Convert all DBs to ~/varnova_cache/
  varnova convert humandb/hg38_dbnsfp47a.txt     --out-dir ~/varnova_cache/
  varnova convert humandb/hg38_gnomad41_exome.txt --out-dir ~/varnova_cache/
  varnova convert humandb/hg38_clinvar_20260606.txt --out-dir ~/varnova_cache/

  # Run with zero-RAM DB access
  varnova table -i sample.vcf \\
    --gene-db humandb/hg38_refGene.txt \\
    --filter-db hg38_dbnsfp47a.txt,hg38_gnomad41_exome.txt,hg38_clinvar.txt \\
    --cache-dir ~/varnova_cache/ \\
    --out-dir results/ -v",
)]
struct ConvertArgs {
    /// .txt database file(s) to convert (space-separated)
    #[arg(value_name = "DB_TXT", num_args = 1..)]
    files: Vec<PathBuf>,

    /// Output directory for .vnidx files (default: same directory as input)
    #[arg(long = "out-dir", value_name = "DIR")]
    out_dir: Option<PathBuf>,
}

fn run_convert(args: ConvertArgs) -> Result<()> {
    for db_path in &args.files {
        let name = db_path.file_name().unwrap().to_str().unwrap();
        let idx_path = db_path.with_file_name(format!("{name}.idx"));

        if !idx_path.exists() {
            anyhow::bail!("no .idx for {name} — cannot convert without .idx sidecar");
        }

        let out_dir = args.out_dir.as_deref()
            .unwrap_or_else(|| db_path.parent().unwrap_or(std::path::Path::new(".")));
        std::fs::create_dir_all(out_dir)?;
        let out_path = out_dir.join(format!("{name}.vnidx"));

        if out_path.exists() {
            println!("  skip    {name}.vnidx (already exists, delete to rebuild)");
            continue;
        }

        let db_gb = db_path.metadata().map(|m| m.len() as f64 / 1e9).unwrap_or(0.0);
        print!("  converting {name} ({:.1} GB) → {}.vnidx ... ", db_gb, name);
        let _ = std::io::stdout().flush();

        let t0 = std::time::Instant::now();
        build_from_txt(db_path, &idx_path, &out_path)
            .with_context(|| format!("failed to convert {name}"))?;
        let out_gb = out_path.metadata().map(|m| m.len() as f64 / 1e9).unwrap_or(0.0);
        println!("done  ({:.1} GB, {:.0}s)", out_gb, t0.elapsed().as_secs_f32());
    }
    println!("\nNow run with: varnova table --cache-dir {} ...",
             args.out_dir.as_deref().unwrap_or(std::path::Path::new(".")).display());
    Ok(())
}

// ── Download subcommand ───────────────────────────────────────────────────────

#[derive(Parser)]
#[command(
    about = "Download annotation databases — no ANNOVAR installation required",
    long_about = "\
Downloads ANNOVAR-format databases directly from source servers.
No Perl, no ANNOVAR installation needed.

AVAILABLE DATABASES:
  Gene:        refGene, ensGene, knownGene
  Population:  gnomad41_exome, gnomad41_genome
  Clinical:    clinvar, intervar
  Variant IDs: avsnp151, avsnp150
  Functional:  dbnsfp47a, dbscsnv11, revel, mcap
  Somatic:     cosmic84_coding

EXAMPLES:
  # Download everything needed for standard germline analysis
  varnova download --db-dir humandb/ --genome hg38 \\
    refGene gnomad41_exome clinvar avsnp151

  # Download + convert to binary format in one step
  varnova download --db-dir humandb/ --genome hg38 \\
    --convert --vnidx-dir ~/varnova_db/ \\
    refGene gnomad41_exome clinvar avsnp151

  # List all available databases
  varnova download --list",
)]
struct DownloadArgs {
    /// Databases to download (space-separated names)
    #[arg(value_name = "DB", num_args = 0..)]
    databases: Vec<String>,

    /// Directory to store downloaded databases
    #[arg(long = "db-dir", value_name = "DIR", default_value = "humandb")]
    db_dir: std::path::PathBuf,

    /// Genome build (default: hg38)
    #[arg(long = "genome", value_name = "BUILD", default_value = "hg38")]
    genome: String,

    /// After download, convert to .vnidx binary format
    #[arg(long = "convert")]
    convert: bool,

    /// Directory for .vnidx files when --convert is used
    #[arg(long = "vnidx-dir", value_name = "DIR")]
    vnidx_dir: Option<std::path::PathBuf>,

    /// List all available databases and exit
    #[arg(long = "list")]
    list: bool,
}

/// Database registry: name → (description, files_to_download, needs_idx)
fn db_registry() -> Vec<(&'static str, &'static str, &'static str, bool)> {
    // (name, description, url_stem, needs_mrna)
    vec![
        // Gene databases
        ("refGene",    "NCBI RefSeq gene definitions",         "refGene",            true),
        ("ensGene",    "Ensembl gene definitions",             "ensGene",            true),
        ("knownGene",  "UCSC KnownGene definitions",           "knownGene",          true),
        // Population frequency
        ("gnomad41_exome",  "gnomAD v4.1 exome frequencies",   "gnomad41_exome",    false),
        ("gnomad41_genome", "gnomAD v4.1 genome frequencies",  "gnomad41_genome",   false),
        ("gnomad40_exome",  "gnomAD v4.0 exome frequencies",   "gnomad40_exome",    false),
        // Clinical
        ("clinvar",    "ClinVar clinical significance (latest)","clinvar_20260606",  false),
        ("intervar",   "InterVar ACMG/AMP classification",      "intervar_20180118", false),
        // Variant IDs
        ("avsnp151",   "dbSNP 151 rsIDs (28 GB)",              "avsnp151",          false),
        ("avsnp150",   "dbSNP 150 rsIDs (13 GB)",              "avsnp150",          false),
        // Functional scores
        ("dbnsfp47a",  "dbNSFP v4.7a — 60+ scores (82 GB)",   "dbnsfp47a",         false),
        ("dbscsnv11",  "dbscSNV splicing scores",              "dbscsnv11",         false),
        ("revel",      "REVEL missense pathogenicity",         "revel",             false),
        ("mcap",       "M-CAP missense pathogenicity",         "mcap",              false),
        // ── Somatic databases ─────────────────────────────────────────────────
        // COSMIC: recurrent somatic mutations (academic use free; commercial license required)
        ("cosmic84_coding",  "COSMIC v84 coding mutations",    "cosmic84_coding",   false),
        ("cosmic100", "COSMIC v100 genome mutations (~5 GB)", "Cosmic_GenomeScreensMutant_v100", false),
        // ClinVar Somatic: NCBI oncogenicity classifications (Oncogenic/Likely Oncogenic/VUS)
        // Download: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar_somatic*.vcf.gz
        ("clinvar_somatic", "ClinVar somatic oncogenicity calls", "clinvar_somatic_20260606", false),
        // CIViC: Clinical Interpretation of Variants in Cancer (free, CC0)
        // Download: https://civicdb.org/releases — nightly-ClinicalEvidenceSummaries.tsv
        ("civic", "CIViC somatic clinical evidence (free, CC0)", "civic_evidence", false),
        // Cancer hotspots: recurrently mutated positions across 10K+ tumors
        // Download: https://www.cancerhotspots.org/#/download
        ("cancer_hotspots", "3D cancer hotspot positions (MSK/Chang 2018)", "cancer_hotspots_v2", false),
        // Cancer Gene Census: COSMIC Tier 1 cancer driver genes
        // Download: https://cancer.sanger.ac.uk/census (free academic)
        ("cancer_gene_census", "COSMIC Cancer Gene Census driver genes", "cancer_gene_census", false),
    ]
}

fn run_download(args: DownloadArgs) -> Result<()> {
    if args.list {
        println!("\nAvailable databases for varnova download:\n");
        println!("{:<20} {}", "Name", "Description");
        println!("{}", "-".repeat(65));
        for (name, desc, _, _) in db_registry() {
            println!("{:<20} {}", name, desc);
        }
        println!("\nUsage: varnova download --db-dir humandb/ refGene gnomad41_exome clinvar\n");
        return Ok(());
    }

    if args.databases.is_empty() {
        println!("No databases specified. Use --list to see available databases.");
        println!("Example: varnova download --db-dir humandb/ refGene gnomad41_exome clinvar");
        return Ok(());
    }

    std::fs::create_dir_all(&args.db_dir)?;
    let base = "http://www.openbioinformatics.org/annovar/download";
    let genome = &args.genome;

    let registry: std::collections::HashMap<&str, (&str, &str, bool)> = db_registry()
        .into_iter()
        .map(|(n, d, s, m)| (n, (d, s, m)))
        .collect();

    for db_name in &args.databases {
        let (desc, stem, has_mrna) = match registry.get(db_name.as_str()) {
            Some(v) => v,
            None => {
                eprintln!("Unknown database: {db_name}. Use --list to see available.");
                continue;
            }
        };

        println!("\nDownloading {} — {}", db_name, desc);

        // Main .txt file
        let txt_gz  = format!("{genome}_{stem}.txt.gz");
        let txt_out = args.db_dir.join(format!("{genome}_{stem}.txt"));

        download_file(&format!("{base}/{txt_gz}"), &args.db_dir.join(&txt_gz), &txt_out)?;

        // .idx file
        let idx_gz  = format!("{genome}_{stem}.txt.idx.gz");
        let idx_out = args.db_dir.join(format!("{genome}_{stem}.txt.idx"));
        let _ = download_file(&format!("{base}/{idx_gz}"), &args.db_dir.join(&idx_gz), &idx_out);

        // mRNA FASTA (for gene DBs)
        if *has_mrna {
            let fa_gz  = format!("{genome}_{stem}Mrna.fa.gz");
            let fa_out = args.db_dir.join(format!("{genome}_{stem}Mrna.fa"));
            let _ = download_file(&format!("{base}/{fa_gz}"), &args.db_dir.join(&fa_gz), &fa_out);
        }

        // Convert to .vnidx if requested
        if args.convert && txt_out.exists() {
            if let Some(ref vdir) = args.vnidx_dir {
                std::fs::create_dir_all(vdir)?;
                let idx_src = args.db_dir.join(format!("{genome}_{stem}.txt.idx"));
                let vnidx   = vdir.join(format!("{genome}_{stem}.txt.vnidx"));
                if idx_src.exists() && !vnidx.exists() {
                    print!("  Converting to .vnidx ... ");
                    let t0 = std::time::Instant::now();
                    build_from_txt(&txt_out, &idx_src, &vnidx)
                        .with_context(|| format!("conversion failed for {db_name}"))?;
                    let mb = vnidx.metadata().map(|m| m.len() as f64/1e9).unwrap_or(0.0);
                    println!("done ({:.1} GB, {:.0}s)", mb, t0.elapsed().as_secs_f32());
                }
            }
        }

        println!("  {} complete → {}", db_name, args.db_dir.display());
    }

    println!("\nAll downloads complete. Databases in: {}", args.db_dir.display());
    if args.convert {
        println!("Binary .vnidx files in: {}",
                 args.vnidx_dir.as_deref().unwrap_or(&args.db_dir).display());
    }
    Ok(())
}

fn download_file(url: &str, gz_path: &std::path::Path, out_path: &std::path::Path) -> Result<()> {
    if out_path.exists() {
        let mb = out_path.metadata().map(|m| m.len() as f64/1e6).unwrap_or(0.0);
        println!("  already exists: {} ({:.0} MB) — skipping", out_path.display(), mb);
        return Ok(());
    }
    print!("  downloading {} ... ", url.split('/').last().unwrap_or(""));
    let _ = std::io::stdout().flush();

    let status = std::process::Command::new("wget")
        .args(["-q", "--show-progress", "-O", &gz_path.to_string_lossy(), url])
        .status();

    match status {
        Ok(s) if s.success() => {
            // decompress
            print!("decompressing ... ");
            let _ = std::io::stdout().flush();
            let dec = std::process::Command::new("gunzip")
                .args(["-f", &gz_path.to_string_lossy()])
                .status();
            if dec.map(|s| s.success()).unwrap_or(false) {
                let mb = out_path.metadata().map(|m| m.len() as f64/1e6).unwrap_or(0.0);
                println!("done ({:.0} MB)", mb);
            } else {
                println!("decompression failed");
            }
            Ok(())
        }
        _ => {
            println!("skipped (not available)");
            Ok(())  // non-fatal: some DBs may not exist for all builds
        }
    }
}

// -- Examples -----------------------------------------------------------------

fn run_examples() {
    print!(concat!(
        "\nVarNova Usage Examples\n",
        "======================\n\n",

        "GENE ANNOTATION\n",
        "---------------\n\n",
        "  RefSeq genes, output to stdout:\n",
        "    varnova gene -i patient.vcf -d humandb/hg38_refGene.txt\n\n",
        "  Ensembl genes, write to file:\n",
        "    varnova gene -i patient.vcf -d humandb/hg38_ensGene.txt -o out.tsv\n\n",
        "  8 threads, show progress:\n",
        "    varnova gene -i cohort.vcf -d humandb/hg38_refGene.txt -o out.tsv -t 8 -v\n\n",
        "  Stream and grep for stopgains:\n",
        "    varnova gene -i patient.vcf -d humandb/hg38_refGene.txt | grep stopgain\n\n",

        "FILTER ANNOTATION\n",
        "-----------------\n\n",
        "  gnomAD v4.1 exome frequencies:\n",
        "    varnova filter -i patient.vcf -d humandb/hg38_gnomad41_exome.txt -l gnomAD_AF\n\n",
        "  ClinVar significance:\n",
        "    varnova filter -i patient.vcf -d humandb/hg38_clinvar_20260606.txt -l ClinVar\n\n",
        "  dbSNP rsIDs:\n",
        "    varnova filter -i patient.vcf -d humandb/hg38_avsnp151.txt -l rsID\n\n",
        "  Keep only ClinVar-matched variants:\n",
        "    varnova filter -i patient.vcf -d humandb/hg38_clinvar_20260606.txt -l ClinVar \\\n",
        "      | awk -F'\\t' '$7==\"YES\"' > hits.tsv\n\n",

        "FULL PIPELINE (TABLE)\n",
        "---------------------\n\n",
        "  Germline: gene + gnomAD + ClinVar\n",
        "    varnova table -i patient.vcf \\\n",
        "      --gene-db   humandb/hg38_refGene.txt \\\n",
        "      --filter-db humandb/hg38_gnomad41_exome.txt \\\n",
        "      --filter-db humandb/hg38_clinvar_20260606.txt \\\n",
        "      --label gnomAD_AF --label ClinVar \\\n",
        "      -o annotated.tsv -v\n\n",
        "  Somatic: gene + gnomAD + ClinVar + COSMIC + dbNSFP\n",
        "    varnova table -i tumor.vcf \\\n",
        "      --gene-db   humandb/hg38_refGene.txt \\\n",
        "      --filter-db humandb/hg38_gnomad41_exome.txt \\\n",
        "      --filter-db humandb/hg38_clinvar_20260606.txt \\\n",
        "      --filter-db humandb/hg38_Cosmic_GenomeScreensMutant_v100.txt \\\n",
        "      --filter-db humandb/hg38_dbnsfp47a.txt \\\n",
        "      --label gnomAD_AF --label ClinVar --label COSMIC --label dbNSFP \\\n",
        "      -o tumor.tsv -t 16 -vv\n\n",
        "  Rare disease: gene + gnomAD genome + ClinVar + InterVar\n",
        "    varnova table -i trio.vcf \\\n",
        "      --gene-db   humandb/hg38_refGene.txt \\\n",
        "      --filter-db humandb/hg38_gnomad41_genome.txt \\\n",
        "      --filter-db humandb/hg38_clinvar_20260606.txt \\\n",
        "      --filter-db humandb/hg38_intervar_20180118.txt \\\n",
        "      --label gnomAD_genome_AF --label ClinVar --label InterVar \\\n",
        "      -o rare.tsv -v\n\n",
        "  Population study: 1000 Genomes all ancestries\n",
        "    varnova table -i cohort.vcf \\\n",
        "      --gene-db   humandb/hg38_refGene.txt \\\n",
        "      --filter-db humandb/hg38_ALL.sites.2015_08.txt \\\n",
        "      --filter-db humandb/hg38_AFR.sites.2015_08.txt \\\n",
        "      --filter-db humandb/hg38_EUR.sites.2015_08.txt \\\n",
        "      --filter-db humandb/hg38_EAS.sites.2015_08.txt \\\n",
        "      --label 1kG_ALL --label 1kG_AFR --label 1kG_EUR --label 1kG_EAS \\\n",
        "      -o population.tsv\n\n",

        "OUTPUT FORMAT\n",
        "-------------\n\n",
        "  Tab-separated with header row:\n",
        "  CHROM  START    END      REF  ALT  FUNC               GENE   DETAIL\n",
        "  1      925952   925952   G    A    nonsynonymous_SNV  SAMD11 NM_015658\n",
        "  17     43094692 43094692 G    A    splicing           BRCA1  NM_007294\n",
        "  17     43106460 43106460 A    T    intronic           BRCA1  NM_007294\n\n",

        "TIPS\n",
        "----\n\n",
        "  -t 0    use all CPU cores (default)\n",
        "  -t 8    use exactly 8 cores\n",
        "  -v      show progress (every 100k variants)\n",
        "  -vv     full debug output\n\n",
        "  Stream output, log to file:\n",
        "    varnova gene -i patient.vcf -d humandb/hg38_refGene.txt -v \\\n",
        "      2>varnova.log | gzip > out.tsv.gz\n\n",
    ));
}
