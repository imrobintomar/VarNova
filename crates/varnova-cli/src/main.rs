use std::io::{self, BufWriter, Write};
use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use rayon::prelude::*;

use varnova_anno::{annotate_filter, annotate_gene, gene::annotate_gene_thresh,
                  PhenotypeDb, gene_disease_columns, phenotype::phenotype_score};
use varnova_io::{build_from_annovar_idx, build_from_txt, load_refgene, DbLookup, MrnaDb, VcfReader};
use varnova_io::db_versions::check_db_versions;

// ── DB path resolver ──────────────────────────────────────────────────────────

/// Expand comma-separated DB specs into resolved absolute PathBufs.
/// Bare filenames (no path separator) are looked up in `db_dir` first,
/// then the current working directory.
/// Resolve DB filenames to absolute paths.
/// Clap already splits on commas via value_delimiter — each entry is one filename.
/// Bare filenames (no directory) are looked up next to the gene DB, then CWD.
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
    version = "0.1.0",
    author  = "VarNova Project",
    about   = "VarNova — fast genomic variant annotator written in Rust",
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

  Filter DBs  hg38_gnomad41_exome.txt    gnomAD v4.1 exome allele frequencies
              hg38_gnomad41_genome.txt   gnomAD v4.1 genome allele frequencies
              hg38_clinvar_20240730.txt  ClinVar clinical significance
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
    --filter-db humandb/hg38_clinvar_20240730.txt \\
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
  Clinical               hg38_clinvar_20240730.txt, hg38_intervar_20180118.txt
  Functional scores      hg38_dbnsfp47a.txt, hg38_revel.txt, hg38_mcap.txt
  Somatic                hg38_Cosmic_GenomeScreensMutant_v100.txt
  Splicing               hg38_dbscsnv11.txt",
    after_help = "\
EXAMPLES:
  # Look up gnomAD allele frequencies
  varnova filter -i patient.vcf -d humandb/hg38_gnomad41_exome.txt -l gnomAD_AF

  # Look up ClinVar, write to file
  varnova filter -i patient.vcf -d humandb/hg38_clinvar_20240730.txt \\
    -l ClinVar_Sig -o clinvar_hits.tsv

  # Filter to only variants found in ClinVar (pipe to awk)
  varnova filter -i patient.vcf -d humandb/hg38_clinvar_20240730.txt -l ClinVar \\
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
    --filter-db humandb/hg38_clinvar_20240730.txt \\
    --label gnomAD_AF --label ClinVar \\
    -o annotated.tsv -v

  # Comprehensive panel: gene + gnomAD + ClinVar + dbSNP + dbNSFP + COSMIC
  varnova table -i tumor.vcf \\
    --gene-db   humandb/hg38_refGene.txt \\
    --filter-db humandb/hg38_gnomad41_exome.txt \\
    --filter-db humandb/hg38_clinvar_20240730.txt \\
    --filter-db humandb/hg38_avsnp151.txt \\
    --filter-db humandb/hg38_dbnsfp47a.txt \\
    --filter-db humandb/hg38_Cosmic_GenomeScreensMutant_v100.txt \\
    --label gnomAD_AF --label ClinVar --label rsID --label dbNSFP --label COSMIC \\
    -o tumor_annotated.tsv -t 16 -vv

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
    ///   --filter-db hg38_dbnsfp47a.txt,hg38_gnomad41_exome.txt,hg38_clinvar_20240416.txt
    ///   --filter-db hg38_gnomad41_exome.txt --filter-db hg38_clinvar_20240416.txt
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

    /// Output directory — one <sample>.annotated.tsv per input VCF
    /// (for single input, omit to stream to stdout)
    #[arg(short = 'o', long = "out-dir", value_name = "DIR")]
    out_dir: Option<PathBuf>,

    /// Number of parallel threads (0 = all available CPU cores)
    #[arg(short = 't', long, value_name = "N", default_value = "0")]
    threads: usize,

    /// Append original VCF columns as named columns (ID, QUAL, FILTER, INFO, FORMAT, samples)
    #[arg(long = "passthrough")]
    passthrough: bool,

    /// Directory containing self-contained .vnidx files (built with 'varnova convert').
    /// When set, VarNova reads ONLY from .vnidx — the .txt files are not accessed at all.
    /// RAM drops from 15+ GB to ~500 MB.
    #[arg(long = "cache-dir", value_name = "DIR")]
    cache_dir: Option<PathBuf>,
}

// ── Entry point ───────────────────────────────────────────────────────────────

fn main() -> Result<()> {
    let cli = Cli::parse();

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
                // if user gave a label AND multiple columns → prefix each with the label
                Some(base) => format!("{base}_{col_name}"),
                // no label override → use the column name from the DB header
                None => col_name.clone(),
            };
            all_col_labels.push(label);
        }
    }

    log::info!("all DBs loaded — now annotating {} sample(s)", n_samples);

    // ── build base header ─────────────────────────────────────────────────────
    let db_headers = all_col_labels.join("\t");
    let pheno_header = if phenotype_db.is_some() {
        if has_phenotype {
            "\tGenCC_Classification\tClinGen_Validity\tOMIM_Inheritance\tOMIM_Gene_MIM\tHPO_Disease_Count\tDisease_Names\tPanelApp_Panels\tPHENO_SCORE"
        } else {
            "\tGenCC_Classification\tClinGen_Validity\tOMIM_Inheritance\tOMIM_Gene_MIM\tHPO_Disease_Count\tDisease_Names\tPanelApp_Panels"
        }
    } else { "" };

    let base_header = format!(
        "Chr\tStart\tEnd\tRef\tAlt\tFunc.refGene\tGene.refGene\tGeneDetail.refGene\tExonicFunc.refGene\tAAChange.refGene\t{db_headers}{pheno_header}"
    );
    // passthrough header resolved per-VCF file (sample names differ); built in loop below
    let passthrough = args.passthrough;

    // ── output directory ─────────────────────────────────────────────────────
    if let Some(ref d) = args.out_dir {
        std::fs::create_dir_all(d)
            .with_context(|| format!("cannot create output dir: {}", d.display()))?;
    }

    // ── ANNOTATE EACH SAMPLE ─────────────────────────────────────────────────
    // DBs use RwLock cache — per-variant DB queries run in parallel via par_iter
    for (idx, vcf_path) in args.inputs.iter().enumerate() {
        let sample = vcf_path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("sample");

        log::info!("[{}/{}] annotating: {}", idx + 1, n_samples, sample);

        // resolve output writer
        let mut writer: Box<dyn Write> = match &args.out_dir {
            Some(dir) => {
                let out_path = dir.join(format!("{sample}.annotated.tsv"));
                Box::new(BufWriter::new(
                    std::fs::File::create(&out_path)
                        .with_context(|| format!("cannot create: {}", out_path.display()))?,
                ))
            }
            None => {
                // single sample → stdout
                Box::new(BufWriter::new(io::stdout().lock()))
            }
        };

        let mut vcf   = VcfReader::open(vcf_path)?;

        // build full header — base + optional passthrough columns (named from VCF #CHROM line)
        let full_header = if passthrough && !vcf.passthrough_headers.is_empty() {
            format!("{}\t{}", base_header, vcf.passthrough_headers.join("\t"))
        } else {
            base_header.clone()
        };
        writeln!(writer, "{full_header}")?;

        let mut count = 0usize;

        while let Some(variant) = vcf.next_variant()? {
            let anno = annotate_gene_thresh(&variant, &index, mrna_db.as_ref(), args.splicing_threshold);

            // parallel when all DBs are in RAM (HashMap) — no disk contention
            // sequential when any DB reads from disk — block cache reduces seeks
            let all_in_memory = dbs.iter().all(|db| db.is_in_memory());

            let db_values: Vec<String> = if all_in_memory {
                dbs.par_iter()
                    .zip(col_specs.par_iter())
                    .flat_map(|(db, specs)| {
                        let idxs: Vec<usize> = specs.iter().map(|&(_, i)| i).collect();
                        annotate_filter(&variant, db, &idxs).values
                    })
                    .collect()
            } else {
                dbs.iter()
                    .zip(col_specs.iter())
                    .flat_map(|(db, specs)| {
                        let idxs: Vec<usize> = specs.iter().map(|&(_, i)| i).collect();
                        annotate_filter(&variant, db, &idxs).values
                    })
                    .collect()
            };

            // build row — append passthrough VCF fields if requested
            let passthrough_str = if passthrough {
                variant.vcf_original.as_deref().unwrap_or(".")
            } else {
                ""
            };

            // phenotype columns — appended automatically when DB is loaded
            let pheno_cols = if let Some(ref pdb) = phenotype_db {
                let c = gene_disease_columns(Some(pdb), &anno.gene);
                if has_phenotype {
                    let score = phenotype_score(pdb, &anno.gene, &patient_terms);
                    format!("\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}",
                            c[0],c[1],c[2],c[3],c[4],c[5],c[6], score)
                } else {
                    format!("\t{}\t{}\t{}\t{}\t{}\t{}\t{}", c[0],c[1],c[2],c[3],c[4],c[5],c[6])
                }
            } else { String::new() };

            if passthrough && !passthrough_str.is_empty() {
                writeln!(
                    writer,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}\t{}",
                    anno.variant.chrom, anno.variant.start, anno.variant.end,
                    anno.variant.ref_al, anno.variant.alt_al,
                    anno.func_str, anno.gene, anno.gene_detail,
                    anno.exonic_func, anno.aa_change_full,
                    db_values.join("\t"), pheno_cols,
                    passthrough_str,
                )?;
            } else {
                writeln!(
                    writer,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}",
                    anno.variant.chrom, anno.variant.start, anno.variant.end,
                    anno.variant.ref_al, anno.variant.alt_al,
                    anno.func_str, anno.gene, anno.gene_detail,
                    anno.exonic_func, anno.aa_change_full,
                    db_values.join("\t"), pheno_cols,
                )?;
            }

            count += 1;
            if count % 100_000 == 0 {
                log::info!("  [{}/{}] {} variants processed...", idx + 1, n_samples, count);
            }
        }

        log::info!("[{}/{}] done: {} variants → {}.annotated.tsv",
            idx + 1, n_samples, count, sample);
    }

    log::info!("all {} samples complete", n_samples);
    Ok(())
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
  varnova convert humandb/hg38_clinvar_20240416.txt --out-dir ~/varnova_cache/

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
        ("clinvar",    "ClinVar clinical significance (latest)","clinvar_20240730",  false),
        ("intervar",   "InterVar ACMG/AMP classification",      "intervar_20180118", false),
        // Variant IDs
        ("avsnp151",   "dbSNP 151 rsIDs (28 GB)",              "avsnp151",          false),
        ("avsnp150",   "dbSNP 150 rsIDs (13 GB)",              "avsnp150",          false),
        // Functional scores
        ("dbnsfp47a",  "dbNSFP v4.7a — 60+ scores (82 GB)",   "dbnsfp47a",         false),
        ("dbscsnv11",  "dbscSNV splicing scores",              "dbscsnv11",         false),
        ("revel",      "REVEL missense pathogenicity",         "revel",             false),
        ("mcap",       "M-CAP missense pathogenicity",         "mcap",              false),
        // Somatic
        ("cosmic84_coding",  "COSMIC v84 coding mutations",    "cosmic84_coding",   false),
        ("cosmic100", "COSMIC v100 genome mutations (5 GB)", "Cosmic_GenomeScreensMutant_v100", false),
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
        "    varnova filter -i patient.vcf -d humandb/hg38_clinvar_20240730.txt -l ClinVar\n\n",
        "  dbSNP rsIDs:\n",
        "    varnova filter -i patient.vcf -d humandb/hg38_avsnp151.txt -l rsID\n\n",
        "  Keep only ClinVar-matched variants:\n",
        "    varnova filter -i patient.vcf -d humandb/hg38_clinvar_20240730.txt -l ClinVar \\\n",
        "      | awk -F'\\t' '$7==\"YES\"' > hits.tsv\n\n",

        "FULL PIPELINE (TABLE)\n",
        "---------------------\n\n",
        "  Germline: gene + gnomAD + ClinVar\n",
        "    varnova table -i patient.vcf \\\n",
        "      --gene-db   humandb/hg38_refGene.txt \\\n",
        "      --filter-db humandb/hg38_gnomad41_exome.txt \\\n",
        "      --filter-db humandb/hg38_clinvar_20240730.txt \\\n",
        "      --label gnomAD_AF --label ClinVar \\\n",
        "      -o annotated.tsv -v\n\n",
        "  Somatic: gene + gnomAD + ClinVar + COSMIC + dbNSFP\n",
        "    varnova table -i tumor.vcf \\\n",
        "      --gene-db   humandb/hg38_refGene.txt \\\n",
        "      --filter-db humandb/hg38_gnomad41_exome.txt \\\n",
        "      --filter-db humandb/hg38_clinvar_20240730.txt \\\n",
        "      --filter-db humandb/hg38_Cosmic_GenomeScreensMutant_v100.txt \\\n",
        "      --filter-db humandb/hg38_dbnsfp47a.txt \\\n",
        "      --label gnomAD_AF --label ClinVar --label COSMIC --label dbNSFP \\\n",
        "      -o tumor.tsv -t 16 -vv\n\n",
        "  Rare disease: gene + gnomAD genome + ClinVar + InterVar\n",
        "    varnova table -i trio.vcf \\\n",
        "      --gene-db   humandb/hg38_refGene.txt \\\n",
        "      --filter-db humandb/hg38_gnomad41_genome.txt \\\n",
        "      --filter-db humandb/hg38_clinvar_20240730.txt \\\n",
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
