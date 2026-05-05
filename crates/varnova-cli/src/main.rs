use std::io::{self, BufWriter, Write};
use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use rayon::prelude::*;

use varnova_anno::{annotate_filter, annotate_gene};
use varnova_io::{load_refgene, DbLookup, VcfReader};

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
    /// Input VCF file (multi-sample VCF supported; only ALT allele is used)
    #[arg(short = 'i', long, value_name = "VCF")]
    input: PathBuf,

    /// Gene database file — hg38_refGene.txt, hg38_ensGene.txt, hg38_knownGene.txt
    #[arg(short = 'd', long, value_name = "REFGENE_TXT")]
    db: PathBuf,

    /// Output TSV file (omit to write to stdout)
    #[arg(short = 'o', long, value_name = "FILE")]
    out: Option<PathBuf>,

    /// Number of parallel threads (0 = use all available CPU cores)
    #[arg(short = 't', long, value_name = "N", default_value = "0")]
    threads: usize,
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
    /// Input VCF file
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
    /// Example: -i s1.vcf -i s2.vcf   or   -i *.vcf
    #[arg(short = 'i', long = "input", value_name = "VCF", num_args = 1..)]
    inputs: Vec<PathBuf>,

    /// Gene database (hg38_refGene.txt / hg38_ensGene.txt / hg38_knownGene.txt)
    #[arg(long, value_name = "REFGENE_TXT")]
    gene_db: PathBuf,

    /// Filter DB file — repeat this flag for each database
    ///
    /// Example: --filter-db gnomad.txt --filter-db clinvar.txt
    #[arg(long = "filter-db", value_name = "DB_TXT", num_args = 0..)]
    filter_dbs: Vec<PathBuf>,

    /// Column label for each filter DB — must be in the same order as --filter-db
    ///
    /// Example: --label gnomAD_AF --label ClinVar
    #[arg(long = "label", value_name = "LABEL", num_args = 0..)]
    labels: Vec<String>,

    /// Output directory — one <sample>.annotated.tsv per input VCF
    /// (for single input, omit to stream to stdout)
    #[arg(short = 'o', long = "out-dir", value_name = "DIR")]
    out_dir: Option<PathBuf>,

    /// Number of parallel threads (0 = all available CPU cores)
    #[arg(short = 't', long, value_name = "N", default_value = "0")]
    threads: usize,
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
        Commands::Examples     => { run_examples(); Ok(()) }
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
        index.transcript_count(),
        index.chrom_count()
    );

    let stdout = io::stdout();
    let mut writer: Box<dyn Write> = match args.out {
        Some(path) => Box::new(BufWriter::new(
            std::fs::File::create(&path)
                .with_context(|| format!("cannot create output: {}", path.display()))?,
        )),
        None => Box::new(BufWriter::new(stdout.lock())),
    };

    // header
    writeln!(writer, "CHROM\tSTART\tEND\tREF\tALT\tFUNC\tGENE\tDETAIL")?;

    let mut vcf = VcfReader::open(&args.input)?;
    let mut count = 0usize;

    while let Some(variant) = vcf.next_variant()? {
        let anno = annotate_gene(&variant, &index);
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            anno.variant.chrom,
            anno.variant.start,
            anno.variant.end,
            anno.variant.ref_al,
            anno.variant.alt_al,
            anno.func.as_str(),
            anno.gene,
            anno.detail,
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
    let db = DbLookup::open(&args.db)?;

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
        let result = annotate_filter(&variant, &db);
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            result.variant.chrom,
            result.variant.start,
            result.variant.end,
            result.variant.ref_al,
            result.variant.alt_al,
            result.score,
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

    // ── resolve labels ───────────────────────────────────────────────────────
    let labels: Vec<String> = if args.labels.is_empty() {
        args.filter_dbs
            .iter()
            .map(|p| {
                p.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("DB")
                    .to_string()
            })
            .collect()
    } else {
        args.labels.clone()
    };

    // ── LOAD GENE DB ONCE ────────────────────────────────────────────────────
    log::info!("loading gene DB: {}", args.gene_db.display());
    let index = load_refgene(&args.gene_db)?;
    log::info!(
        "gene index ready: {} transcripts, {} chromosomes",
        index.transcript_count(),
        index.chrom_count()
    );

    // ── LOAD ALL FILTER DBs ONCE ─────────────────────────────────────────────
    log::info!("loading {} filter DB(s) — this happens once for all {} samples...",
        args.filter_dbs.len(), n_samples);

    let dbs: Vec<DbLookup> = args
        .filter_dbs
        .iter()
        .map(|p| {
            log::info!("  indexing: {}", p.file_name().unwrap_or_default().to_string_lossy());
            let db = DbLookup::open(p);
            log::info!("  done: {}", p.file_name().unwrap_or_default().to_string_lossy());
            db
        })
        .collect::<Result<_>>()?;

    log::info!("all DBs loaded — now annotating {} sample(s)", n_samples);

    // ── header line (same for every sample) ─────────────────────────────────
    let db_headers = labels.join("\t");
    let header = format!("CHROM\tSTART\tEND\tREF\tALT\tFUNC\tGENE\tDETAIL\t{db_headers}");

    // ── output directory ─────────────────────────────────────────────────────
    if let Some(ref d) = args.out_dir {
        std::fs::create_dir_all(d)
            .with_context(|| format!("cannot create output dir: {}", d.display()))?;
    }

    // ── ANNOTATE EACH SAMPLE (DBs already in memory / OS page cache) ─────────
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

        writeln!(writer, "{header}")?;

        let mut vcf   = VcfReader::open(vcf_path)?;
        let mut count = 0usize;

        while let Some(variant) = vcf.next_variant()? {
            let anno = annotate_gene(&variant, &index);

            // query all filter DBs in parallel
            let scores: Vec<String> = dbs
                .par_iter()
                .map(|db| annotate_filter(&variant, db).score)
                .collect();

            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                anno.variant.chrom,
                anno.variant.start,
                anno.variant.end,
                anno.variant.ref_al,
                anno.variant.alt_al,
                anno.func.as_str(),
                anno.gene,
                anno.detail,
                scores.join("\t"),
            )?;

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
