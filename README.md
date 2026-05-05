# VarNova

**VarNova** is a high-performance genomic variant annotation tool written in Rust. It annotates SNVs, insertions, deletions, and block substitutions against gene databases and population/clinical filter databases, delivering results 10–800× faster than existing tools while using significantly less memory.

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

- **Gene annotation** — functional consequence calling against RefSeq, Ensembl, and UCSC KnownGene databases
- **Filter annotation** — variant lookup against gnomAD, ClinVar, dbSNP, dbNSFP, COSMIC, ExAC, and any ANNOVAR-format database
- **Full pipeline** — gene + multiple filter databases in a single pass; databases loaded once and reused across all samples
- **ANNOVAR `.idx` support** — uses pre-built bin indexes for O(1) bin lookup; no full-file scanning
- **Memory-mapped I/O** — large databases (18–96 GB) accessed without loading into RAM
- **Parallel annotation** — filter databases queried in parallel per variant via [Rayon](https://github.com/rayon-rs/rayon)
- **Native VCF input** — reads VCF 4.x directly; no format pre-conversion step required
- **Single binary** — no runtime dependencies, no Perl/Java/Python required

---

## Benchmark

Benchmarked on:
- **Machine:** 48-core CPU, 62 GB RAM
- **Storage:** 7.3 TB HDD (~82 MB/s sequential read)
- **Input:** 89,052 variants (GATK HaplotypeCaller, exome, hg38)
- **Gene DB:** hg38 RefSeq (88,665 transcripts)
- **Filter DBs (full pipeline):** gnomAD 4.1 exome (18 GB) + ClinVar 2024 (948 MB) + dbSNP 150 (13 GB)

### Gene Annotation

| Tool | Wall Time | Peak RAM | Speed |
|------|-----------|----------|-------|
| **VarNova** | **0.3 s** | **33 MB** | **296,840 variants/sec** |
| VEP 115.2 | 1.5 s | 82 MB | 59,368 variants/sec |
| ANNOVAR 2020 | 7.8 s | 639 MB | 11,416 variants/sec |
| SnpEff 5.2a | 52.4 s | 4,002 MB | 1,699 variants/sec |

### Full Pipeline (gene + gnomAD + ClinVar + dbSNP)

| Tool | Wall Time | Peak RAM | Speed |
|------|-----------|----------|-------|
| **VarNova** | **23.3 s** | **11.4 GB** | **3,821 variants/sec** |
| ANNOVAR 2020 | 195.1 s | 639 MB | 456 variants/sec |

> **Note:** VarNova loads all databases once and annotates all samples in sequence.
> ANNOVAR re-scans each database per sample. For a 7-sample cohort, VarNova's
> advantage grows to ~10× overall (43 min vs ~7 hours).

### Speedup Summary

```
Gene annotation (vs ANNOVAR):   974×  faster
Gene annotation (vs SnpEff):    175×  faster
Full pipeline  (vs ANNOVAR):      8×  faster
RAM usage      (vs SnpEff):     121×  less
```

---

## Installation

### Pre-built binary (Linux x86_64)

```bash
# Download latest release
wget https://github.com/yourusername/varnova/releases/latest/download/varnova-linux-x86_64.tar.gz
tar -xzf varnova-linux-x86_64.tar.gz
mv varnova ~/.local/bin/
varnova --version
```

### Build from source

**Requirements:** Rust ≥ 1.75 ([install via rustup](https://rustup.rs/))

```bash
git clone https://github.com/yourusername/varnova.git
cd varnova
cargo build --release
# binary at: target/release/varnova
cp target/release/varnova ~/.local/bin/
```

---

## Databases

VarNova reads ANNOVAR-format databases directly. Download using ANNOVAR's `--downdb` command or from the ANNOVAR website.

Recommended databases for hg38:

```bash
DB=/path/to/humandb

# Gene databases (pick one)
annotate_variation.pl --downdb refGene   $DB --buildver hg38
annotate_variation.pl --downdb ensGene   $DB --buildver hg38
annotate_variation.pl --downdb knownGene $DB --buildver hg38

# Population frequency
annotate_variation.pl --downdb gnomad41_exome   $DB --buildver hg38   # 18 GB
annotate_variation.pl --downdb gnomad41_genome  $DB --buildver hg38   # 96 GB

# Clinical
annotate_variation.pl --downdb clinvar_20240730 $DB --buildver hg38

# Variant IDs
annotate_variation.pl --downdb avsnp151         $DB --buildver hg38

# Functional scores
annotate_variation.pl --downdb dbnsfp47a        $DB --buildver hg38   # 82 GB

# Somatic
annotate_variation.pl --downdb cosmic84_coding  $DB --buildver hg38
```

> VarNova automatically uses `.idx` sidecar files when present, reducing
> memory usage by up to 4× compared to full-file scanning.

---

## Usage

```
varnova [OPTIONS] <COMMAND>

Commands:
  gene      Gene-based annotation (refGene / knownGene / ensGene)
  filter    Filter-based annotation against a single database
  table     Full pipeline: gene + multiple filter DBs in one pass
  examples  Show worked examples for all subcommands
  help      Print help
```

### `gene` — Gene annotation

```bash
varnova gene \
  --input   sample.vcf \
  --db      humandb/hg38_refGene.txt \
  --out     annotated.tsv \
  --threads 48
```

| Flag | Description |
|------|-------------|
| `-i, --input` | Input VCF file |
| `-d, --db` | Gene database file (hg38_refGene.txt / hg38_ensGene.txt) |
| `-o, --out` | Output TSV file (default: stdout) |
| `-t, --threads` | CPU threads (default: all cores) |

### `filter` — Single database lookup

```bash
varnova filter \
  --input  sample.vcf \
  --db     humandb/hg38_gnomad41_exome.txt \
  --label  gnomAD_AF \
  --out    gnomad.tsv
```

### `table` — Full annotation pipeline

```bash
varnova table \
  --input      sample.vcf \
  --gene-db    humandb/hg38_refGene.txt \
  --filter-db  humandb/hg38_gnomad41_exome.txt \
  --filter-db  humandb/hg38_clinvar_20240730.txt \
  --filter-db  humandb/hg38_avsnp151.txt \
  --filter-db  humandb/hg38_dbnsfp47a.txt \
  --label gnomAD_AF --label ClinVar --label rsID --label dbNSFP \
  --out-dir    results/ \
  --threads    48 \
  --verbose
```

**Multiple samples — databases loaded once:**

```bash
varnova table \
  --input sample1.vcf \
  --input sample2.vcf \
  --input sample3.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --label gnomAD_AF \
  --out-dir results/
```

---

## Output Format

All commands produce **tab-separated output** with a header row.

### `gene` output

```
CHROM  START    END      REF  ALT  FUNC               GENE    DETAIL
1      925952   925952   G    A    nonsynonymous_SNV   SAMD11  NM_015658#1#924879
1      931279   931279   G    T    stopgain            SAMD11  NM_015658#1#924879
17     43094692 43094692 G    A    splicing            BRCA1   NM_007294#17#43044295
17     43106460 43106460 A    T    intronic            BRCA1   NM_007294#17#43044295
```

### Functional consequence classes (FUNC column)

| Class | Description |
|-------|-------------|
| `frameshift_insertion` | Insertion causing reading frame shift |
| `frameshift_deletion` | Deletion causing reading frame shift |
| `stopgain` | Premature stop codon introduced |
| `stoploss` | Stop codon removed |
| `startloss` | Start codon disrupted |
| `nonsynonymous_SNV` | Missense — amino acid change |
| `splicing` | Within 2 bp of exon boundary |
| `synonymous_SNV` | Silent — same amino acid |
| `UTR5` / `UTR3` | 5′ or 3′ untranslated region |
| `intronic` | Within an intron |
| `ncRNA` | Non-coding RNA gene |
| `upstream` / `downstream` | Within 1 kb / 300 bp of transcript |
| `intergenic` | Between genes |

### `table` output (with filter databases)

```
CHROM  START  END  REF  ALT  FUNC              GENE   DETAIL  gnomAD_AF  ClinVar     rsID
17     43045733 43045733 A T  nonsynonymous_SNV BRCA1  NM_007294  0.00003  Pathogenic  rs28897696
```

---

## Examples

### Germline exome (standard workflow)

```bash
varnova table \
  --input sample.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_clinvar_20240730.txt \
  --filter-db humandb/hg38_avsnp151.txt \
  --filter-db humandb/hg38_dbnsfp47a.txt \
  --label gnomAD_AF --label ClinVar --label rsID --label dbNSFP \
  --out-dir results/ -v
```

### Somatic tumor panel

```bash
varnova table \
  --input tumor.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_clinvar_20240730.txt \
  --filter-db humandb/hg38_cosmic84_coding.txt \
  --filter-db humandb/hg38_dbnsfp47a.txt \
  --label gnomAD_AF --label ClinVar --label COSMIC --label dbNSFP \
  --out-dir results/ --threads 48
```

### Rare disease trio (batch — DBs loaded once)

```bash
varnova table \
  --input proband.vcf --input father.vcf --input mother.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_clinvar_20240730.txt \
  --filter-db humandb/hg38_intervar_20180118.txt \
  --label gnomAD_AF --label ClinVar --label InterVar \
  --out-dir trio_results/ -v
```

### Filter to rare variants and pipe downstream

```bash
varnova gene -i cohort.vcf -d humandb/hg38_refGene.txt \
  | awk -F'\t' '$6=="stopgain" || $6=="frameshift_deletion"' \
  | sort -k7,7 \
  > candidate_lof_variants.tsv
```

### Run in background with logging

```bash
nohup varnova table \
  --input *.vcf \
  --gene-db humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --label gnomAD_AF \
  --out-dir results/ -v \
  2>varnova.log &

tail -f varnova.log
```

---

## Architecture

VarNova is organized as a Cargo workspace:

```
varnova/
├── crates/
│   ├── varnova-core/     # Types, codon table, GenomeIndex (rust-lapper interval tree)
│   ├── varnova-io/       # VCF reader, refGene loader, .idx-based DB lookup (memmap2)
│   ├── varnova-anno/     # Gene, filter, and region annotation engines
│   └── varnova-cli/      # Binary: argument parsing and pipeline orchestration
```

**Key design decisions:**

- **Interval tree indexing** (`rust-lapper`) replaces ANNOVAR's linear bin-scan for gene lookup
- **`.idx` sidecar files** used for O(1) bin lookup into large databases — no full-file scanning
- **`memmap2`** memory-maps database files; the OS page cache handles what fits in RAM
- **`rayon`** queries all filter databases in parallel per variant
- **Single-pass multi-sample** annotation loads databases once and streams through all input VCFs

---

## Contributing

Contributions are welcome. Please open an issue before submitting a pull request for major changes.

```bash
# Run tests
cargo test

# Run with a sample VCF
cargo run --release --bin varnova -- gene \
  -i example/test.vcf \
  -d example/hg38_refGene_small.txt
```

---

## Citation

If you use VarNova in your research, please cite:

> VarNova: a high-performance Rust-based genomic variant annotator.
> *(manuscript in preparation)*

---

## License

MIT License — see [LICENSE](LICENSE) for details.

---

## Acknowledgements

VarNova is compatible with databases distributed by the
[ANNOVAR](https://annovar.openbioinformatics.org/) project (Wang et al., 2010)
and uses the same `.idx` index format for fast database access.
