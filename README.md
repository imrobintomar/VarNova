# VarNova

**VarNova** is a robust high-performance genomic variant annotation platform written in Rust that combines ultra-fast annotation, codon-aware variant interpretation, HGVS generation, automatic gene–disease annotation, ACMG-based classification, multi-database integration, Python API support, and parallel processing into a single scalable engine for clinical and research genomics.with automatic gene-disease context from HPO, GenCC, ClinGen, OMIM, and PanelApp.

[![Rust](https://img.shields.io/badge/built%20with-Rust-orange?logo=rust)](https://www.rust-lang.org/)
[![License: Non-Commercial](https://img.shields.io/badge/License-Non--Commercial-blue.svg)](LICENSE)
[![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS-lightgrey)]()
[![Python](https://img.shields.io/badge/Python-bindings-blue?logo=python)](crates/varnova-py/)

---

## Table of Contents

- [Features](#features)
- [Benchmark](#benchmark)
- [Installation](#installation)
- [Databases](#databases)
- [Phenotype Databases](#phenotype-databases)
- [Usage](#usage)
- [Output Format](#output-format)
- [Python API](#python-api)
- [Examples](#examples)
- [Architecture](#architecture)
- [Citation](#citation)

---

## Features

- **Fastest annotation tool** — 14× faster than ANNOVAR, 10.7× faster than VEP, 86× faster than SnpEff
- **ANNOVAR-compatible output** — identical columns: `Func.refGene`, `Gene.refGene`, `GeneDetail.refGene`, `ExonicFunc.refGene`, `AAChange.refGene`
- **Automatic gene-disease annotation** — 7 extra columns added to every variant with zero configuration:
  - `GenCC_Classification` — gene-disease confidence (Definitive/Strong/Moderate/Limited)
  - `ClinGen_Validity` — ClinGen expert-curated gene validity
  - `OMIM_Inheritance` — inheritance pattern (AD/AR/XL/MT)
  - `OMIM_Gene_MIM` — OMIM gene MIM number (links to omim.org/entry/MIM)
  - `HPO_Disease_Count` — number of HPO-associated diseases
  - `Disease_Names` — top disease names from HPO/HPOA
  - `PanelApp_Panels` — Genomics England clinical panels (Green/Amber)
- **Codon-aware classification** — `synonymous SNV`, `nonsynonymous SNV`, `stopgain`, `stoploss`, `startloss` via mRNA FASTA (auto-detected)
- **HGVS notation** — `NM_001005484:exon1:c.421A>G:p.Thr141Ala` for SNVs and indels
- **All transcripts** — comma-separated AAChange for every overlapping transcript
- **Multi-allelic expansion** — one row per ALT allele (matches ANNOVAR exactly)
- **Binary database format** — `.vnidx` on NVMe for maximum speed
- **ACMG auto-classification** — automated Pathogenic/VUS/Benign (9 criteria)
- **Python API** — PyO3 bindings for Jupyter/Snakemake/Nextflow
- **Stdin pipe** — `bcftools sort vcf | varnova table --input -`
- **Single binary** — no Perl, Java, or Python runtime needed

---

## Benchmark

| Parameter | Value |
|-----------|-------|
| Machine | 48-core CPU, 62 GB RAM, NVMe + 7.3 TB HDD |
| Input | 89,052 variants (GATK HaplotypeCaller, exome, hg38) |
| Filter DBs | gnomAD 4.1 exome + ClinVar 2024 + dbSNP 151 (`.vnidx` on NVMe) |

### Tier 1 — Gene Annotation Only

| Tool | Wall Time | Speed | vs VarNova |
|------|-----------|-------|-----------|
| **VarNova** | **0.8 s** | **111,315 v/s** | — |
| ANNOVAR 2020 | 7.3 s | 12,198 v/s | 9.1× slower |
| SnpEff 5.2a | 53.6 s | 1,661 v/s | 67× slower |
| VEP 115.2 | 69.5 s | 1,281 v/s | 87× slower |

### Tier 2 — Full Pipeline

| Tool | Wall Time | Speed | Output | vs VarNova |
|------|-----------|-------|--------|-----------|
| **VarNova** | **18.9 s** | **4,711 v/s** | **90,188** | — |
| ANNOVAR 2020 | 263.8 s | 337 v/s | 90,188 | **14× slower** |
| VEP 115.2 | 202.4 s | 439 v/s | 89,052 | **10.7× slower** |
| SnpEff 5.2a | 1,619 s | 54 v/s | — | **86× slower** |

> VarNova and ANNOVAR produce identical output variant counts (90,188).

---

## Installation

### Pre-built binary (Linux x86_64)

```bash
wget https://github.com/imrobintomar/VarNova/releases/latest/download/varnova-linux-x86_64.tar.gz
tar -xzf varnova-linux-x86_64.tar.gz
mv varnova ~/.local/bin/
varnova --version
```

### Build from source

```bash
# Source code is private — contact author for access
# Binary available at: https://github.com/imrobintomar/VarNova/releases
```

### Build fully static binary (runs on any Linux)

```bash
sudo apt install musl-tools
RUSTFLAGS='-C target-feature=+crt-static' \
  cargo build --release --target x86_64-unknown-linux-musl
```

---

## Databases

VarNova downloads databases directly — **no ANNOVAR installation required**:

```bash
# List all available databases
varnova download --list

# Download standard germline panel (gene + population + clinical + variant IDs)
varnova download --db-dir humandb/ --genome hg38 \
  refGene gnomad41_exome clinvar avsnp151

# Download + convert to binary format in one step (fastest performance)
varnova download --db-dir humandb/ --genome hg38 \
  --convert --vnidx-dir ~/varnova_db/ \
  refGene gnomad41_exome clinvar avsnp151

# Download all databases for comprehensive annotation
varnova download --db-dir humandb/ --genome hg38 \
  refGene gnomad41_exome clinvar avsnp151 dbnsfp47a intervar cosmic84_coding
```

Available databases:

| Name | Description | Size |
|---|---|---|
| `refGene` | NCBI RefSeq gene definitions + mRNA | 300 MB |
| `gnomad41_exome` | gnomAD v4.1 exome allele frequencies | 18 GB |
| `gnomad41_genome` | gnomAD v4.1 genome allele frequencies | 96 GB |
| `clinvar` | ClinVar clinical significance | 1 GB |
| `avsnp151` | dbSNP 151 rsIDs | 28 GB |
| `dbnsfp47a` | dbNSFP v4.7a (SIFT, PolyPhen2, CADD, REVEL, AlphaMissense...) | 82 GB |
| `intervar` | InterVar ACMG/AMP classification | 11 GB |
| `cosmic84_coding` | COSMIC v84 somatic mutations | 87 MB |
| `dbscsnv11` | dbscSNV splicing scores | 537 MB |

### Convert to binary format (one-time, for max speed)

```bash
mkdir -p ~/varnova_db

varnova convert humandb/hg38_gnomad41_exome.txt  --out-dir ~/varnova_db/
varnova convert humandb/hg38_clinvar_20260606.txt --out-dir ~/varnova_db/
varnova convert humandb/hg38_avsnp151.txt         --out-dir ~/varnova_db/
varnova convert humandb/hg38_dbnsfp47a.txt        --out-dir ~/varnova_db/
```

---

## Phenotype Databases

Download once — VarNova loads them automatically on every run:

```bash
bash scripts/download_phenotype_dbs.sh ~/varnova_db/phenotype/
bash scripts/download_panelapp.sh ~/varnova_db/phenotype/
```

| Database | Content | Size |
|----------|---------|------|
| HPO `phenotype_to_genes.txt` | Gene → HPO terms (5,251 genes) | 63 MB |
| HPO `phenotype.hpoa` | Disease names (12,997 diseases) | 34 MB |
| GenCC `gencc_submissions.tsv` | Gene-disease confidence levels (6,087 genes) | 25 MB |
| ClinGen `clingen_gene_validity.csv` | Expert-curated gene validity (2,956 genes) | 1 MB |
| OMIM `mim2gene.txt` | Gene MIM numbers + inheritance | 2 MB |
| PanelApp `panelapp_genes.tsv` | 400+ clinical gene panels (Green/Amber) | 30 MB |

After setup, every output row automatically includes:

```
Gene    | GenCC        | ClinGen      | Inh | MIM    | #Dis | Disease names              | Panels
BRCA1   | Definitive   | Definitive   | AD  | 113705 | 84   | Breast-ovarian cancer;...  | Hereditary BRCA(Green)
ATP7B   | Definitive   | Definitive   | AR  | 606882 |  8   | Wilson disease;...         | Wilson disease(Green)
PSAP    | Definitive   | Definitive   | AR  | 176801 | 11   | Infantile Krabbe;Gaucher;..| Lysosomal disorders(Green)
OR4F5   | No_Known_Dis | No_Known_Dis | .   | 100640 |  0   | .                          | .
```

---

## Usage

```
varnova [OPTIONS] <COMMAND>

Commands:
  gene      Gene-based annotation (refGene / ensGene / knownGene)
  filter    Single database lookup
  table     Full pipeline: gene + multiple filter DBs
  download  Download databases — no ANNOVAR installation required
  index     Build binary index (.vnidx)
  convert   Convert .txt DB to self-contained .vnidx (NVMe-optimised)
  examples  Show worked examples
```

### `table` — Full annotation pipeline

```bash
varnova table \
  --input      sample.vcf \
  --gene-db    humandb/hg38_refGene.txt \
  --filter-db  hg38_gnomad41_exome.txt,hg38_clinvar_20260606.txt,hg38_avsnp151.txt \
  --cache-dir  ~/varnova_db/ \
  --out-dir    results/ \
  --threads    48
```

**Multiple samples — databases loaded once:**

```bash
varnova table \
  --input proband.vcf --input father.vcf --input mother.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20260606.txt \
  --cache-dir ~/varnova_db/ \
  --out-dir   results/
```

**Sorted VCF pipe (fastest for large DBs):**

```bash
bcftools sort sample.vcf | varnova table \
  --input - \
  --gene-db humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_avsnp151.txt \
  --cache-dir ~/varnova_db/ \
  --out-dir results/
```

---

## Output Format

Tab-separated, ANNOVAR multianno-compatible column names.

### Standard columns (always present)

```
Chr  Start  End  Ref  Alt
  Func.refGene        exonic | intronic | splicing | UTR5 | UTR3 | upstream | downstream | intergenic
  Gene.refGene        BRCA1
  GeneDetail.refGene  transcript details for non-exonic variants
  ExonicFunc.refGene  nonsynonymous SNV | synonymous SNV | stopgain | stoploss | frameshift ...
  AAChange.refGene    BRCA1:NM_007294:exon10:c.981A>T:p.Lys327Asn,...
  [DB columns...]     all columns from each filter database
```

### Phenotype columns (automatic when databases downloaded)

```
  GenCC_Classification   Definitive | Strong | Moderate | Limited | No_Known_Disease
  ClinGen_Validity       Definitive | Strong | Moderate | Limited | No_Known_Disease
  OMIM_Inheritance       AD | AR | XL | XLD | XLR | MT | .
  OMIM_Gene_MIM          113705  →  https://omim.org/entry/113705
  HPO_Disease_Count      84
  Disease_Names          Breast-ovarian cancer, familial 1; Fanconi anemia; ...
  PanelApp_Panels        Hereditary breast and ovarian cancer(Green)|...
```

---

## Python API

```bash
pip install maturin
cd crates/varnova-py && maturin develop --release
```

```python
import varnova

# Create annotator (loads gene DB + phenotype DBs automatically)
ann = varnova.VarnovaAnnotator("humandb/hg38_refGene.txt")
ann.add_filter_db("hg38_gnomad41_exome.txt", label="gnomAD_AF",
                  cache_dir="~/varnova_db")
ann.add_filter_db("hg38_clinvar_20260606.txt", label="ClinVar",
                  cache_dir="~/varnova_db")

# Single variant
result = ann.annotate_variant("chr17", 43045733, "A", "T")
print(result["gene"])         # BRCA1
print(result["exonic_func"])  # nonsynonymous SNV
print(result["gencc"])        # Definitive
print(result["inheritance"])  # AD
print(result["panelapp"])     # Hereditary breast and ovarian cancer(Green)

# Whole VCF → pandas DataFrame
import pandas as pd
results = ann.annotate_vcf("patient.vcf")
df = pd.DataFrame(results)

# Filter: rare + Definitive gene + exonic
candidates = df[
    (df["gnomAD_AF"].astype(float) < 0.001) &
    (df["gencc"] == "Definitive") &
    (df["func"] == "exonic")
].sort_values("gnomAD_AF")
print(candidates[["gene","exonic_func","aa_change","gnomAD_AF","disease_names"]])
```

---

## Examples

### Germline exome

```bash
varnova table \
  --input sample.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20260606.txt,hg38_avsnp151.txt,hg38_dbnsfp47a.txt \
  --cache-dir ~/varnova_db/ \
  --out-dir results/ -v
```

### Somatic tumor

```bash
varnova table \
  --input tumor.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20260606.txt,hg38_cosmic84_coding.txt \
  --cache-dir ~/varnova_db/ \
  --out-dir results/
```

### Rare disease trio

```bash
varnova table \
  --input proband.vcf --input father.vcf --input mother.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db hg38_gnomad41_exome.txt,hg38_clinvar_20260606.txt,hg38_intervar_20180118.txt \
  --cache-dir ~/varnova_db/ \
  --out-dir trio_results/ -v
```

### Select specific columns

```bash
varnova table \
  --input sample.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_dbnsfp47a.txt \
  --db-columns AlphaMissense_score,AlphaMissense_pred,CADD_phred,REVEL_score \
  --cache-dir ~/varnova_db/ \
  --out-dir results/
```

---

## Architecture

```
varnova/
├── crates/
│   ├── varnova-core/   # Types, codon table, interval tree (rust-lapper)
│   ├── varnova-io/     # VCF reader, refGene + mRNA loader, smart DB index
│   │                   # HashMap (O(1)) | binary mmap | self-contained .vnidx
│   ├── varnova-anno/   # Gene annotation, codon-aware exonic, ACMG classifier,
│   │                   # phenotype annotation (GenCC+ClinGen+OMIM+HPO+PanelApp)
│   ├── varnova-cli/    # Binary: clap args, pipeline orchestration
│   └── varnova-py/     # Python bindings (PyO3)
```

| Component | Technology | Benefit |
|-----------|-----------|---------|
| Gene lookup | `rust-lapper` interval tree | O(log n) vs ANNOVAR O(n) |
| DB index (< 1 GB) | FxHashMap | O(1) in-RAM, parallel |
| DB index (≥ 1 GB) | Binary mmap sorted array | Less RAM, binary search |
| `.vnidx` on NVMe | Self-contained binary | 14× faster than HDD .txt |
| Position filter | Raw byte scan before parse | 66× speedup for gnomAD |
| Multi-DB per variant | `rayon` par_iter (31 cores) | Parallel queries |
| Phenotype DB | HPO+GenCC+ClinGen+OMIM+PanelApp | Automatic disease context |
| Python API | PyO3 | Zero-copy Rust↔Python |

---

## Citation

> VarNova: the fastest Rust-based genomic variant annotator with ANNOVAR-compatible
> output, automatic gene-disease annotation (GenCC, ClinGen, OMIM, HPO, PanelApp),
> and PyO3 Python bindings.
> *(manuscript in preparation)*

---

## License

VarNova Non-Commercial Research License — free for academic, educational, and
non-commercial research use. Commercial use requires prior written permission
from the copyright holder. See [LICENSE](LICENSE) for full terms.

## Acknowledgements

Compatible with [ANNOVAR](https://annovar.openbioinformatics.org/) databases.
Gene-disease annotations from [HPO](https://hpo.jax.org/), [GenCC](https://thegencc.org/),
[ClinGen](https://clinicalgenome.org/), [OMIM](https://omim.org/),
and [PanelApp](https://panelapp.genomicsengland.co.uk/).
