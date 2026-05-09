# VarNova

**VarNova** is a high-performance genomic variant annotation tool written in Rust. It annotates SNVs, insertions, deletions, and block substitutions against gene databases and population/clinical filter databases — delivering results faster than every published annotation tool while producing ANNOVAR-compatible output.

[![Rust](https://img.shields.io/badge/built%20with-Rust-orange?logo=rust)](https://www.rust-lang.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS-lightgrey)]()

---

## Table of Contents

- [Features](#features)
- [Benchmark](#benchmark)
- [Installation](#installation)
- [Databases](#databases)
- [Usage](#usage)
- [Output Format](#output-format)
- [Examples](#examples)
- [Architecture](#architecture)
- [Contributing](#contributing)
- [License](#license)

---

## Features

<<<<<<< HEAD
- **Gene annotation** - functional consequence calling against RefSeq, Ensembl, and UCSC KnownGene databases
- **Filter annotation** - variant lookup against gnomAD, ClinVar, dbSNP, dbNSFP, COSMIC, ExAC, and any ANNOVAR-format database
- **Full pipeline** - gene + multiple filter databases in a single pass; databases loaded once and reused across all samples
- **ANNOVAR `.idx` support** - uses pre-built bin indexes for O(1) bin lookup; no full-file scanning
- **Memory-mapped I/O** - large databases (18–96 GB) accessed without loading into RAM
- **Parallel annotation** - filter databases queried in parallel per variant via [Rayon](https://github.com/rayon-rs/rayon)
- **Native VCF input** - reads VCF 4.x directly; no format pre-conversion step required
- **Single binary** - no runtime dependencies, no Perl/Java/Python required
=======
- **ANNOVAR-compatible output** — identical column names and format: `Func.refGene`, `Gene.refGene`, `GeneDetail.refGene`, `ExonicFunc.refGene`, `AAChange.refGene`
- **Codon-aware classification** — correctly assigns `synonymous SNV`, `nonsynonymous SNV`, `stopgain`, `stoploss`, `startloss` using mRNA sequences; mRNA FASTA auto-detected
- **HGVS notation** — outputs `NM_001005484:exon1:c.421A>G:p.Thr141Ala` per transcript
- **All transcripts** — comma-separated AAChange for every overlapping transcript per gene
- **Full pipeline in one pass** — gene annotation + multiple filter databases loaded once, reused across all samples
- **All DB columns by default** — outputs every column from each database automatically; no flags required
- **Smart index selection** — auto-selects HashMap (O(1)) or binary mmap index based on database size
- **Native VCF input** — no format pre-conversion required
- **Single binary** — no Perl, Java, or Python runtime needed
>>>>>>> 1023a7c (Improve VarNova annotation engine and benchmarking pipeline)

---

## Benchmark

Benchmarked on:
<<<<<<< HEAD
- **Machine:** 48-core CPU, 62 GB RAM
- **Storage:** 7.3 TB HDD 
- **Input:** 89,052 variants (GATK HaplotypeCaller, exome, hg38)
- **Gene DB:** hg38 RefSeq (88,665 transcripts)
- **Filter DBs (full pipeline):** gnomAD 4.1 exome + ClinVar + dbSNP150
=======
>>>>>>> 1023a7c (Improve VarNova annotation engine and benchmarking pipeline)

| Parameter | Value |
|-----------|-------|
| Machine | 48-core CPU, 62 GB RAM |
| Storage | 7.3 TB HDD (~82 MB/s) |
| Input | 89,052 variants (GATK HaplotypeCaller, exome, hg38) |
| Gene DB | hg38 RefSeq (88,665 transcripts + mRNA FASTA) |
| Filter DBs | gnomAD 4.1 exome + ClinVar 2024 + dbSNP 150 |

### Tier 1 — Gene Annotation Only

| Tool | Wall Time | CPU Time | Speed |
|------|-----------|----------|-------|
<<<<<<< HEAD
| **VarNova** | **0.3 s** | **33 MB** | **296,840 variants/sec** |
| VEP  | 1.5 s | 82 MB | 59,368 variants/sec |
| ANNOVAR  | 7.8 s | 639 MB | 11,416 variants/sec |
| SnpEff  | 52.4 s | 4,002 MB | 1,699 variants/sec |
=======
| **VarNova** | **0.9 s** | **0.52 s** | **98,946 variants/sec** |
| ANNOVAR 2020 | 8.0 s | 7.42 s | 11,131 variants/sec |
| VEP 115.2 | 42.6 s | 985.9 s | 2,090 variants/sec |
| SnpEff 5.2a | 52.4 s | 82.84 s | 1,699 variants/sec |
>>>>>>> 1023a7c (Improve VarNova annotation engine and benchmarking pipeline)

### Tier 2 — Full Pipeline (gene + gnomAD + ClinVar + dbSNP)

<<<<<<< HEAD
| Tool | Wall Time | Peak RAM | Speed |
|------|-----------|----------|-------|
| **VarNova** | **23.3 s** | **11.4 GB** | **3,821 variants/sec** |
| ANNOVAR  | 195.1 s | 639 MB | 456 variants/sec |

=======
| Tool | Wall Time | CPU Time | Speed | vs VarNova |
|------|-----------|----------|-------|-----------|
| **VarNova** | **29.0 s** | **507.7 s** | **3,070 variants/sec** | — |
| VEP 115.2 | 65.3 s | 1,442.5 s | 1,363 variants/sec | 2.3× slower |
| ANNOVAR 2020 | 185.2 s | 180.5 s | 480 variants/sec | 6.4× slower |
| SnpEff 5.2a | ~1,839 s | ~1,764 s | ~48 variants/sec | 63× slower |

> VarNova processes ALL transcripts per gene and produces ANNOVAR-identical output columns.  
> VEP ran with dbNSFP 4.7a + gnomAD + ClinVar plugins across 48 forks.  
> SnpEff ran with SnpSift for multi-database annotation.
>>>>>>> 1023a7c (Improve VarNova annotation engine and benchmarking pipeline)

### Speedup Summary

```
Gene annotation vs ANNOVAR  :   8.9×  faster
Gene annotation vs VEP      :  47.3×  faster
Gene annotation vs SnpEff   :  58.2×  faster
Full pipeline   vs ANNOVAR  :   6.4×  faster
Full pipeline   vs VEP      :   2.3×  faster
Full pipeline   vs SnpEff   :  63.4×  faster
```

---

## Installation


<<<<<<< HEAD
=======
```bash
wget https://github.com/yourusername/varnova/releases/latest/download/varnova-linux-x86_64.tar.gz
tar -xzf varnova-linux-x86_64.tar.gz
mv varnova ~/.local/bin/
varnova --version
```
>>>>>>> 1023a7c (Improve VarNova annotation engine and benchmarking pipeline)

### Build from source

**Requirements:** Rust ≥ 1.75 ([install via rustup](https://rustup.rs/))

```bash
git clone https://github.com/imrobintomar/varnova.git
cd varnova
cargo build --release
cp target/release/varnova ~/.local/bin/
```

---


<<<<<<< HEAD
=======
VarNova reads ANNOVAR-format databases directly.

```bash
DB=/path/to/humandb

# Gene databases (mRNA FASTA auto-detected alongside gene DB)
annotate_variation.pl --downdb refGene   $DB --buildver hg38
annotate_variation.pl --downdb ensGene   $DB --buildver hg38
annotate_variation.pl --downdb knownGene $DB --buildver hg38

# Population frequency
annotate_variation.pl --downdb gnomad41_exome   $DB --buildver hg38   # 18 GB
annotate_variation.pl --downdb gnomad41_genome  $DB --buildver hg38   # 96 GB

# Clinical significance
annotate_variation.pl --downdb clinvar_20240730 $DB --buildver hg38

# Variant IDs
annotate_variation.pl --downdb avsnp151         $DB --buildver hg38   # 28 GB

# Functional scores (SIFT, PolyPhen2, CADD, REVEL, AlphaMissense, etc.)
annotate_variation.pl --downdb dbnsfp47a        $DB --buildver hg38   # 82 GB

# ACMG classification
annotate_variation.pl --downdb intervar_20180118 $DB --buildver hg38

# Somatic mutations
annotate_variation.pl --downdb cosmic84_coding  $DB --buildver hg38
```

> **mRNA auto-detection:** VarNova automatically finds `hg38_refGeneMrna.fa` alongside `hg38_refGene.txt`. No `--mrna-fa` flag needed.

> **Binary index:** Run `varnova index --all humandb/` once after downloading to build fast binary indexes.

---
>>>>>>> 1023a7c (Improve VarNova annotation engine and benchmarking pipeline)

## Usage

```
varnova [OPTIONS] <COMMAND>

Commands:
  gene      Gene-based annotation (refGene / knownGene / ensGene)
  filter    Filter-based annotation against a single database
  table     Full pipeline: gene + multiple filter DBs in one pass
  index     Build binary index (.vnidx) for filter databases
  convert   Convert .txt DB to self-contained .vnidx
  examples  Show worked examples
```

### `gene` — Gene annotation

```bash
varnova gene \
  --input  sample.vcf \
  --db     humandb/hg38_refGene.txt \
  --out    annotated.tsv \
  --threads 48
```

mRNA FASTA is auto-detected. All coding SNVs get HGVS notation, correct consequence class, and exon number.

| Flag | Description |
|------|-------------|
| `-i, --input` | Input VCF file |
| `-d, --db` | Gene database (hg38_refGene.txt / hg38_ensGene.txt) |
| `-o, --out` | Output TSV (default: stdout) |
| `-t, --threads` | CPU threads (default: all cores) |
| `--mrna-fa` | Override mRNA FASTA path (auto-detected by default) |
| `--no-mrna` | Disable codon-aware classification |

### `table` — Full annotation pipeline

```bash
varnova table \
  --input      sample.vcf \
  --gene-db    humandb/hg38_refGene.txt \
  --filter-db  hg38_gnomad41_exome.txt,hg38_clinvar_20240730.txt,hg38_avsnp151.txt \
  --out-dir    results/ \
  --threads    48 \
  --verbose
```

Comma-separated filter DBs. Bare filenames resolved relative to gene DB directory.

**Multiple samples — databases loaded once:**

```bash
varnova table \
  --input proband.vcf --input father.vcf --input mother.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20240730.txt \
  --out-dir   results/
```

---

## Output Format

Tab-separated with header row. Column names identical to ANNOVAR multianno format.

### Column structure

```
Chr   Start   End   Ref   Alt
  Func.refGene          exonic | intronic | splicing | UTR5 | UTR3 | upstream | downstream | intergenic
  Gene.refGene          BRCA1
  GeneDetail.refGene    transcript details for non-exonic variants
  ExonicFunc.refGene    nonsynonymous SNV | synonymous SNV | stopgain | stoploss | frameshift insertion | ...
  AAChange.refGene      BRCA1:NM_007294:exon10:c.981A>T:p.Lys327Asn,BRCA1:NM_007297:exon9:c.840A>T:p.Lys280Asn
  [DB columns...]       all columns from each filter database
```

### Functional classes (ExonicFunc.refGene)

| Class | Description |
|-------|-------------|
| `synonymous SNV` | Silent — same amino acid |
| `nonsynonymous SNV` | Missense — amino acid change |
| `stopgain` | Premature stop codon introduced |
| `stoploss` | Stop codon removed |
| `startloss` | Start codon disrupted |
| `frameshift insertion` | Insertion shifting reading frame |
| `frameshift deletion` | Deletion shifting reading frame |
| `frameshift substitution` | Block substitution shifting frame |

### Example output

```
Chr  Start    End      Ref  Alt  Func.refGene  Gene.refGene  GeneDetail  ExonicFunc.refGene   AAChange.refGene
1    69270    69270    A    G    exonic        OR4F5         .           synonymous SNV       OR4F5:NM_001005484:exon1:c.180A>G:p.Ser60Ser
1    69511    69511    A    G    exonic        OR4F5         .           nonsynonymous SNV    OR4F5:NM_001005484:exon1:c.421A>G:p.Thr141Ala
17   43045733 43045733 A    T    exonic        BRCA1         .           nonsynonymous SNV    BRCA1:NM_007294:exon10:c.981A>T:p.Lys327Asn,...
1    925952   925952   G    A    intronic      SAMD11        NM_015658   .                    .
17   43094692 43094692 G    A    splicing      BRCA1         NM_007294:exon9:splicing  .      .
```

---

## Examples

### Germline exome (standard clinical workflow)

```bash
varnova table \
  --input sample.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20240730.txt,hg38_avsnp151.txt,hg38_dbnsfp47a.txt \
  --out-dir results/ -v
```

### Somatic tumor panel

```bash
varnova table \
  --input tumor.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20240730.txt,hg38_cosmic84_coding.txt \
  --out-dir results/ --threads 48
```

### Rare disease trio (batch — DBs loaded once for all 3 samples)

```bash
varnova table \
  --input proband.vcf --input father.vcf --input mother.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20240730.txt,hg38_intervar_20180118.txt \
  --out-dir trio_results/ -v
```

### Select specific database columns

```bash
varnova table \
  --input sample.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_dbnsfp47a.txt \
  --db-columns gnomad41_exome_AF,gnomad41_exome_AF_afr,gnomad41_exome_AF_eas,gnomad41_exome_AF_nfe \
  --db-columns SIFT_score,Polyphen2_HDIV_score,CADD_phred,REVEL_score,AlphaMissense_score \
  --out-dir results/
```

### Filter for high-impact variants

```bash
varnova gene -i cohort.vcf -d humandb/hg38_refGene.txt \
  | awk -F'\t' '$9 ~ /stopgain|frameshift/' \
  > high_impact.tsv
```

### Run in background with logging

```bash
nohup varnova table \
  --input *.vcf \
  --gene-db humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20240730.txt \
  --out-dir results/ -v \
  2>varnova.log &
tail -f varnova.log
```

---

<<<<<<< HEAD

**Key design decisions:**

- **Interval tree indexing** (`rust-lapper`)  for gene lookup
- **`.idx` sidecar files** used for O(1) bin lookup into large databases — no full-file scanning
- **`memmap2`** memory-maps database files; the OS page cache handles what fits in RAM
- **`rayon`** queries all filter databases in parallel per variant
- **Single-pass multi-sample** annotation loads databases once and streams through all input VCFs
=======
## Architecture

```
varnova/
├── crates/
│   ├── varnova-core/     # Types, codon table, interval tree (rust-lapper)
│   ├── varnova-io/       # VCF reader, refGene loader, mRNA FASTA loader,
│   │                     # smart DB index (HashMap / binary mmap / self-contained)
│   ├── varnova-anno/     # Gene annotation (all transcripts), codon-aware exonic
│   │                     # classification, filter annotation with block cache
│   └── varnova-cli/      # Binary: argument parsing and pipeline orchestration
```

**Key design decisions:**

| Component | Technology | Benefit |
|-----------|-----------|---------|
| Gene lookup | `rust-lapper` interval tree | O(log n) vs ANNOVAR's O(n) bin scan |
| DB index (small .idx < 1 GB) | FxHashMap | O(1) in-RAM, parallel across DBs |
| DB index (large .idx ≥ 1 GB) | Binary mmap sorted array | Less RAM, binary search |
| Self-contained mode | `.vnidx` format | No source .txt needed at runtime |
| Codon classification | In-memory mRNA FASTA | One mRNA lookup per gene (not per transcript) |
| Multi-DB per variant | `rayon` `par_iter_mut` | All in-RAM DBs queried in parallel |
| Multi-sample batch | Single DB load pass | N× speedup for cohort annotation |
| Block cache | Per-DB last-bin cache | Reduces disk seeks for large DBs |
>>>>>>> 1023a7c (Improve VarNova annotation engine and benchmarking pipeline)

---

## Contributing

```bash
cargo test           # run all tests
cargo build --release
```

---

## Citation

If you use VarNova in your research, please cite:

<<<<<<< HEAD
> VarNova: a high-performance Rust-based genomic variant annotator
=======
> VarNova: a high-performance Rust-based genomic variant annotator with ANNOVAR-compatible
> output and codon-aware consequence classification.
> *(manuscript in preparation)*

---

## License

MIT License — see [LICENSE](LICENSE) for details.
>>>>>>> 1023a7c (Improve VarNova annotation engine and benchmarking pipeline)

---

## Acknowledgements

VarNova is compatible with databases distributed by the
[ANNOVAR](https://annovar.openbioinformatics.org/) project (Wang et al., 2010)
and produces output identical in column structure to ANNOVAR's multianno format.
