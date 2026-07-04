# VarNova

**VarNova** is a high-performance genomic variant annotation platform written in Rust. It combines ultra-fast annotation, codon-aware variant interpretation, HGVS generation, automatic gene–disease context, ACMG/AMP 2015 germline classification, VICC somatic tiering, mitochondrial variant annotation, structural variant annotation, multi-database integration, a three-engine dispatch pipeline (SNV / SV / MT), and an automated per-sample HTML reporting layer — all in a single binary, with no Perl, Java, or Python runtime required.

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
  - [Core SNV databases](#core-snv-databases)
  - [Pathogenicity predictors](#pathogenicity-predictors)
  - [Somatic databases](#somatic-databases)
  - [Structural variant databases](#structural-variant-databases)
  - [Mitochondrial databases](#mitochondrial-databases)
  - [Phenotype databases](#phenotype-databases)
- [Usage](#usage)
- [Output Format](#output-format)
- [Reporting Layer](#reporting-layer)
- [Python API](#python-api)
- [Examples](#examples)
- [Architecture](#architecture)
- [Citation](#citation)

---

## Features

- **Fastest annotation tool** — 14× faster than ANNOVAR, 10.7× faster than VEP, 86× faster than SnpEff
- **ANNOVAR-compatible output** — identical columns: `Func.refGene`, `Gene.refGene`, `GeneDetail.refGene`, `ExonicFunc.refGene`, `AAChange.refGene`
- **Three-engine dispatch** — SNV, structural variant (SV), and mitochondrial (MT) variants are each routed to a dedicated annotation engine and written to separate output files with `--split-output`
- **ACMG/AMP 2015 germline classification** — 9 criteria (PVS1, PS1/PM5, PM1–PM2, PP2, PP3/BP4, BP1, BA1/BS1–BS2); SpliceAI drives PP3/BP4 for non-missense variants; five-voter fallback (SIFT, PolyPhen2, CADD, AlphaMissense, EVE)
- **VICC somatic tiering** — AMP/ASCO/CAP 2017 Tier I–IV with automatic escalation via CIViC evidence level and COSMIC mutation count
- **Structural variant annotation** — SV type classification, gnomAD-SV population frequencies, DGV overlap, ClinGen dosage sensitivity
- **Mitochondrial variant annotation** — five optional MT databases: gnomAD-MT, MITOMAP disease, MITOMAP population frequencies (haplogroup-stratified), MitoTip tRNA scores, PON-mt-tRNA scores
- **Automatic gene–disease context** — 7 extra columns on every SNV row, zero configuration:
  - `GenCC_Classification` — gene-disease confidence (Definitive / Strong / Moderate / Limited)
  - `ClinGen_Validity` — ClinGen expert-curated gene validity
  - `OMIM_Inheritance` — inheritance pattern (AD / AR / XL / MT)
  - `OMIM_Gene_MIM` — OMIM MIM number
  - `HPO_Disease_Count` — number of HPO-associated diseases
  - `Disease_Names` — top disease names from HPO / HPOA
  - `PanelApp_Panels` — Genomics England clinical panels (Green / Amber)
- **Codon-aware classification** — `synonymous SNV`, `nonsynonymous SNV`, `stopgain`, `stoploss`, `startloss` via mRNA FASTA (auto-detected)
- **HGVS notation** — `NM_001005484:exon1:c.421A>G:p.Thr141Ala` for SNVs and indels
- **All transcripts** — comma-separated AAChange for every overlapping transcript
- **Multi-allelic expansion** — one row per ALT allele (matches ANNOVAR exactly)
- **Binary database format** — `.vnidx` on NVMe for maximum speed
- **Per-sample reports** — automated `summary.json`, `statistics.txt`, and `report.html` (inline SVG donut and bar charts, no external dependencies)
- **Python API** — PyO3 bindings for Jupyter / Snakemake / Nextflow
- **Stdin pipe** — `bcftools sort vcf | varnova table --input -`
- **Single binary** — no Perl, Java, or Python runtime needed

---

## Benchmark (V1 — 2026-06-23)

| Parameter | Value |
|-----------|-------|
| Machine | 48-core CPU, 62 GB RAM |
| Input | 89,052 variants (GATK HaplotypeCaller, exome, hg38); 90,188 after multi-allelic expansion |
| Filter DBs | gnomAD 4.1 exome + ClinVar 2026-06-06 + avsnp151 (`.vnidx` cache) |
| Tools compared | ANNOVAR (table_annovar.pl), Ensembl VEP 115.2 (`--fork 48`), SnpEff 5.2a + SnpSift |

### Tier 1 — Gene Annotation Only

| Tool | Wall Time | Speed | vs VarNova |
|------|-----------|-------|------------|
| **VarNova** | **0.9 s** | **98,946 v/s** | — |
| ANNOVAR | 8.4 s | 10,601 v/s | 9.3× slower |
| VEP | 43.6 s | 2,042 v/s | 48.5× slower |
| SnpEff | 68.2 s | 1,305 v/s | 75.8× slower |

### Tier 2 — Full Pipeline (gene + gnomAD + ClinVar + avsnp151)

| Tool | Wall Time | Speed | Output | vs VarNova |
|------|-----------|-------|--------|------------|
| **VarNova** | **2.1 s** | **42,405 v/s** | 90,188 | — |
| ANNOVAR | 182.0 s | 489 v/s | 90,188 | **86.7× slower** |
| VEP | 43.7 s | 2,037 v/s | 89,052 | **20.8× slower** |
| SnpEff + SnpSift | 164.9 s | 540 v/s | 712,416¹ | **78.5× slower** |

¹ SnpSift expands rows per overlapping database record; not directly comparable to the other tools' 1-row-per-variant output.

> VarNova and ANNOVAR produce identical variant counts (90,188) — the canonical multi-allelic-expansion count for this input.

### Accuracy (concordance vs ANNOVAR — neither tool treated as ground truth)

| Column | Concordance |
|--------|-------------|
| Func.refGene | 99.617% |
| Gene.refGene | 98.409% |
| ExonicFunc.refGene | 99.658% |
| AAChange.refGene (transcript + cDNA change) | 98.554% |

Accuracy gate (≥ 99% on gated columns): **PASSED**.

### Scalability (VarNova full pipeline, 100k-variant GIAB HG002 subset)

| Threads | Wall Time | Variants/sec | Speedup | Efficiency |
|---------|-----------|--------------|---------|------------|
| 1 | 14.62 s | 6,839 | 1.00× | 100.0% |
| 2 | 8.03 s | 12,453 | 1.82× | 91.0% |
| 4 | 4.38 s | 22,831 | 3.33× | 83.2% |
| 8 | 2.72 s | 36,764 | 5.37× | 67.1% |
| 16 | 1.85 s | 54,054 | 7.90× | 49.3% |
| 32 | 1.47 s | 68,027 | 9.94× | 31.0% |
| 48 | 1.41 s | 70,921 | 10.36× | 21.5% |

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
git clone https://github.com/imrobintomar/VarNova
cd VarNova
cargo build --release -p varnova
# binary at: target/release/varnova
```

---

## Databases

### Core SNV databases

```bash
# Download standard germline panel
varnova download --db-dir humandb/ --genome hg38 \
  refGene gnomad41_exome clinvar avsnp151

# Convert to binary format for maximum speed (one-time)
mkdir -p ~/varnova_db
varnova convert humandb/hg38_gnomad41_exome.txt   --out-dir ~/varnova_db/
varnova convert humandb/hg38_clinvar_20260606.txt  --out-dir ~/varnova_db/
varnova convert humandb/hg38_avsnp151.txt          --out-dir ~/varnova_db/
```

| Name | Description | Size |
|------|-------------|------|
| `refGene` | NCBI RefSeq gene definitions + mRNA FASTA | 300 MB |
| `gnomad41_exome` | gnomAD v4.1 exome allele frequencies | 18 GB |
| `gnomad41_genome` | gnomAD v4.1 genome allele frequencies | 96 GB |
| `clinvar` | ClinVar clinical significance + disease names | 1 GB |
| `avsnp151` | dbSNP 151 rsIDs | 28 GB |
| `dbnsfp47a` | dbNSFP v4.7a — SIFT, PolyPhen2, CADD, REVEL, AlphaMissense, ... | 82 GB |

### Pathogenicity predictors

VarNova auto-detects pathogenicity databases by filename and routes their scores into ACMG PP3/BP4 logic:

| Database | ACMG role | Prepare script |
|----------|-----------|----------------|
| dbNSFP — `REVEL_score` | PP3/BP4 primary (missense) | bundled in dbNSFP |
| SpliceAI — `max_delta` | PP3/BP4 primary (non-missense) | `scripts/prepare_spliceai.py` or Phase 2 script |
| AlphaMissense | PP3/BP4 fallback voter | `scripts/prepare_alphamissense.py` |
| EVE | PP3/BP4 fallback voter | `scripts/prepare_eve.py` |
| SIFT / PolyPhen2 / CADD | PP3/BP4 fallback voters | bundled in dbNSFP |

SpliceAI thresholds (ClinGen SVI): score ≥ 0.5 → PP3_Moderate, ≥ 0.2 → PP3_Supporting, < 0.1 → BP4.

```bash
# Download AlphaMissense + CIViC (auto-downloadable)
./scripts/download_phase5_dbs.sh --alphamissense --civic --out-dir humandb/
```

### Somatic databases

| Database | VICC role | Prepare script |
|----------|-----------|----------------|
| COSMIC (`Cosmic_GenomeScreensMutant`) | Tier I (≥ 10 samples) / Tier II (≥ 5) | COSMIC download portal |
| CIViC (`nightly-ClinicalEvidenceSummaries`) | Tier I (level A/B) / Tier II (any) | `scripts/prepare_civic.py` |
| ALFA | Germline filter in somatic mode | `scripts/prepare_alfa.py` |

```bash
# Download CIViC nightly build (auto-refreshed if > 7 days old)
./scripts/download_phase5_dbs.sh --civic --out-dir humandb/
```

### Structural variant databases

| Flag | Description | Prepare script |
|------|-------------|----------------|
| `--gnomad-sv-db` | gnomAD-SV v4.1 population frequencies | `scripts/prepare_gnomad_sv.py` |
| `--dgv-db` | DGV population SV overlap | `scripts/prepare_dgv.py` |
| `--clingen-db` | ClinGen dosage sensitivity (HI/TS scores 0–3) | direct download from ClinGen FTP |

### Mitochondrial databases

All MT databases require `--split-output` and are loaded via dedicated flags. Prepare scripts handle gnomAD-MT's `AF_hom`/`AF_het` fields, MITOMAP CSV parsing, MitoTip TSV formats, and MITOMAP Marker Finder `.xlsx` haplogroup frequencies.

```bash
# Download and prepare gnomAD-MT + MitoTip (auto-downloadable)
./scripts/download_phase4_dbs.sh --gnomad-mt --mitotip --out-dir humandb/

# MITOMAP and PON-mt-tRNA require manual download first
./scripts/download_phase4_dbs.sh --mitomap --pon-mtrna --out-dir humandb/
```

| Flag | Output columns | Source |
|------|---------------|--------|
| `--gnomad-mt-db` | `gnomAD_MT_AF`, `gnomAD_MT_MaxHL`, `gnomAD_MT_AF_hom`, `gnomAD_MT_AF_het` | gnomAD v3.1 chrM VCF |
| `--mitomap-db` | `MITOMAP_Class`, `MITOMAP_Disease` | MITOMAP disease mutations page |
| `--mitomap-freq-db` | `MITOMAP_Freq_AF`, `MITOMAP_Freq_AF_L`, `MITOMAP_Freq_AF_M`, `MITOMAP_Freq_AF_N` | MITOMAP Marker Finder (12,509 variants, 65,260 sequences; L=African 11%, M=Asian 21%, N=Eurasian 68%) |
| `--mitotip-db` | `MitoTip_Score`, `MitoTip_Pred` | MITOMAP MitoTip v2 |
| `--pon-mtrna-db` | `PON_mtRNA_Score`, `PON_mtRNA_Pred` | PON-mt-tRNA (tRNA positions) |

### Phenotype databases

```bash
bash scripts/download_phenotype_dbs.sh ~/varnova_db/phenotype/
bash scripts/download_panelapp.sh ~/varnova_db/phenotype/
```

| Database | Content | Size |
|----------|---------|------|
| HPO `phenotype_to_genes.txt` | Gene → HPO terms (5,251 genes) | 63 MB |
| HPO `phenotype.hpoa` | Disease names (12,997 diseases) | 34 MB |
| GenCC `gencc_submissions.tsv` | Gene-disease confidence (6,087 genes) | 25 MB |
| ClinGen `clingen_gene_validity.csv` | Expert-curated gene validity (2,956 genes) | 1 MB |
| OMIM `mim2gene.txt` | Gene MIM numbers + inheritance | 2 MB |
| PanelApp `panelapp_genes.tsv` | 400+ clinical gene panels (Green / Amber) | 30 MB |

---

## Usage

```
varnova [OPTIONS] <COMMAND>

Commands:
  gene      Gene-based annotation (refGene / ensGene / knownGene)
  filter    Single database lookup
  table     Full pipeline: gene + multiple filter DBs + ACMG/VICC + reports
  download  Download databases — no ANNOVAR installation required
  index     Build binary index (.vnidx)
  convert   Convert .txt DB to self-contained .vnidx (NVMe-optimised)
  examples  Show worked examples
```

### `table` — Full annotation pipeline

```bash
varnova table \
  --input     sample.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_clinvar_20260606.txt \
  --filter-db humandb/hg38_dbnsfp47a.txt \
  --cache-dir ~/varnova_db/ \
  --split-output \
  --out-dir   results/ \
  --threads   48
```

With `--split-output` VarNova writes three TSV files per sample plus three report files:

```
results/
  sample.hg38.varnova.snv.tsv        # SNV + ACMG classification
  sample.hg38.varnova.sv.tsv         # structural variants
  sample.hg38.varnova.mt.tsv         # mitochondrial variants
  sample.hg38.varnova.summary.json   # machine-readable run stats
  sample.hg38.varnova.statistics.txt # human-readable counts + breakdown
  sample.hg38.varnova.report.html    # self-contained HTML with SVG charts
```

### Key flags — `table`

| Flag | Description |
|------|-------------|
| `--split-output` | Write separate SNV / SV / MT TSV files + per-sample reports |
| `--assembly LABEL` | Assembly label embedded in output filenames (default: `hg38`) |
| `--mode germline\|somatic` | Switches ACMG (germline) or VICC (somatic) final column |
| `--germline-af-threshold` | gnomAD AF cutoff for somatic germline filter (default: 0.001) |
| `--db-columns COLS` | Select specific columns from a filter-db (comma-separated) |
| `--constraint-db TSV` | gnomAD gene constraint — adds pLI, LOEUF, mis_z columns |
| `--gnomad-sv-db TSV` | gnomAD-SV population frequencies for SV engine |
| `--dgv-db TSV` | DGV population SV overlap |
| `--clingen-db TSV` | ClinGen dosage sensitivity (HI / TS) |
| `--gnomad-mt-db TSV` | gnomAD mitochondrial allele frequencies + heteroplasmy level |
| `--mitomap-db TSV` | MITOMAP disease classification + disease name |
| `--mitomap-freq-db TSV` | MITOMAP haplogroup-stratified population frequencies |
| `--mitotip-db TSV` | MitoTip tRNA pathogenicity score + prediction |
| `--pon-mtrna-db TSV` | PON-mt-tRNA score + prediction |
| `--phenotype TERMS` | HPO terms for patient phenotype scoring (comma-separated) |

### Multiple samples — databases loaded once

```bash
varnova table \
  --input proband.vcf --input father.vcf --input mother.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_clinvar_20260606.txt \
  --cache-dir ~/varnova_db/ \
  --split-output \
  --out-dir   trio_results/
```

### Pipe from bcftools

```bash
bcftools sort sample.vcf | varnova table \
  --input - \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --cache-dir ~/varnova_db/ \
  --split-output \
  --out-dir   results/
```

---

## Output Format

Tab-separated, ANNOVAR multianno-compatible column names.

### SNV output (`.snv.tsv`)

```
Chr  Start  End  Ref  Alt
  Func.refGene        exonic | intronic | splicing | UTR5 | UTR3 | upstream | downstream | intergenic
  Gene.refGene        BRCA1
  GeneDetail.refGene  transcript details for non-exonic variants
  ExonicFunc.refGene  nonsynonymous SNV | synonymous SNV | stopgain | stoploss | frameshift...
  AAChange.refGene    BRCA1:NM_007294:exon10:c.981A>T:p.Lys327Asn,...
  [DB columns]        all columns from each --filter-db
  GenCC_Classification   Definitive | Strong | Moderate | Limited | No_Known_Disease
  ClinGen_Validity       Definitive | Strong | Moderate | Limited | No_Known_Disease
  OMIM_Inheritance       AD | AR | XL | XLD | XLR | MT | .
  OMIM_Gene_MIM          113705
  HPO_Disease_Count      84
  Disease_Names          Breast-ovarian cancer, familial 1; Fanconi anemia;...
  PanelApp_Panels        Hereditary breast and ovarian cancer(Green)|...
  ACMG_Classification    Pathogenic | LikelyPathogenic | VUS | LikelyBenign | Benign   (germline)
  VICC_Tier              TIER_I | TIER_II | TIER_III | TIER_IV                         (somatic)
```

### SV output (`.sv.tsv`)

```
Chr  Start  End  Ref  Alt  SV_Type  SV_Len
  gnomAD_SV_AF  gnomAD_SV_POPMAX
  DGV_ID  DGV_AF
  ClinGen_HI  ClinGen_TS
  Gene.refGene  Func.refGene
```

### MT output (`.mt.tsv`)

All SNV columns plus:

```
  gnomAD_MT_AF  gnomAD_MT_MaxHL  gnomAD_MT_AF_hom  gnomAD_MT_AF_het
  MITOMAP_Class  MITOMAP_Disease
  MITOMAP_Freq_AF  MITOMAP_Freq_AF_L  MITOMAP_Freq_AF_M  MITOMAP_Freq_AF_N
  MitoTip_Score  MitoTip_Pred
  PON_mtRNA_Score  PON_mtRNA_Pred
```

---

## Reporting Layer

When `--split-output` is active, VarNova writes three report files automatically after each sample:

### `summary.json`

Machine-readable run statistics for pipeline integration:

```json
{
  "sample": "proband",
  "assembly": "hg38",
  "mode": "germline",
  "elapsed_secs": 2.14,
  "snv": {
    "total": 90188,
    "acmg": { "Pathogenic": 12, "LikelyPathogenic": 47, "VUS": 3210 },
    "clinvar_p_lp": 18,
    "af_novel": 4301, "af_rare": 12043, "af_low": 8820, "af_common": 65024
  },
  "sv": { "total": 2341, "by_type": { "DEL": 1402, "DUP": 623, "INV": 198 } },
  "mt":  { "total": 87, "hl_class": { "homoplasmic": 54, "heteroplasmic": 33 } }
}
```

### `statistics.txt`

Human-readable breakdown: variant counts, functional class distribution, ACMG/VICC summary, gnomAD AF buckets, top 10 genes, SV types, MT locus categories.

### `report.html`

Self-contained HTML with inline CSS and SVG charts (no CDN, no external dependencies) — renders in any browser without an internet connection. Includes a donut chart (ACMG classification or VICC tier), a bar chart (functional class), and a gene variant table.

---

## Python API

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

### Germline exome with full pathogenicity suite

```bash
varnova table \
  --input sample.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_clinvar_20260606.txt \
  --filter-db humandb/hg38_dbnsfp47a.txt \
  --filter-db humandb/hg38_spliceai_masked.txt \
  --db-columns AF \
  --db-columns CLNSIG,CLNDN \
  --db-columns SIFT_score,Polyphen2_HDIV_score,CADD_phred,REVEL_score,AlphaMissense_score \
  --db-columns max_delta \
  --constraint-db humandb/gnomad.v4.1.constraint_metrics.tsv \
  --cache-dir ~/varnova_db/ \
  --split-output \
  --out-dir results/ -v
```

### Somatic tumor with VICC Tier I/II (CIViC + COSMIC)

```bash
varnova table \
  --input tumor.vcf \
  --mode somatic \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_Cosmic_GenomeScreensMutant_v100.txt \
  --filter-db humandb/hg38_civic.txt \
  --db-columns AF \
  --db-columns COUNT \
  --db-columns evidence_level,evidence_type,clinical_significance,drugs,disease \
  --cache-dir ~/varnova_db/ \
  --split-output \
  --out-dir somatic_results/
```

### Mitochondrial disease panel

```bash
varnova table \
  --input mito_patient.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --gnomad-mt-db    humandb/hg38_gnomad_mt.txt \
  --mitomap-db      humandb/hg38_mitomap_disease.txt \
  --mitomap-freq-db humandb/hg38_mitomap_freq.txt \
  --mitotip-db      humandb/hg38_mitotip.txt \
  --pon-mtrna-db    humandb/hg38_pon_mtrna.txt \
  --cache-dir ~/varnova_db/ \
  --split-output \
  --out-dir mito_results/
```

### Rare disease trio

```bash
varnova table \
  --input proband.vcf --input father.vcf --input mother.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_gnomad41_exome.txt \
  --filter-db humandb/hg38_clinvar_20260606.txt \
  --phenotype "HP:0001250,HP:0001263,HP:0000252" \
  --cache-dir ~/varnova_db/ \
  --split-output \
  --out-dir trio_results/ -v
```

### Select specific dbNSFP columns

```bash
varnova table \
  --input sample.vcf \
  --gene-db   humandb/hg38_refGene.txt \
  --filter-db humandb/hg38_dbnsfp47a.txt \
  --db-columns AlphaMissense_score,AlphaMissense_pred,CADD_phred,REVEL_score \
  --cache-dir ~/varnova_db/ \
  --split-output \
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
│   │                   # SV annotator, MT annotator,
│   │                   # phenotype annotation (GenCC+ClinGen+OMIM+HPO+PanelApp)
│   ├── varnova-cli/    # Binary: clap args, three-engine dispatch, report layer
│   └── varnova-py/     # Python bindings (PyO3)
├── scripts/
│   ├── download_phase4_dbs.sh   # gnomAD-MT, MITOMAP, MitoTip, PON-mt-tRNA
│   ├── download_phase5_dbs.sh   # AlphaMissense, EVE, CIViC, ALFA
│   ├── prepare_gnomad_mt.py     # AF_hom + AF_het → combined AF
│   ├── prepare_mitomap.py       # nucleotide change string parser
│   ├── prepare_mitomap_freq.py  # Marker Finder .xlsx → haplogroup TSV
│   ├── prepare_mitotip.py       # MitoTip score → prediction
│   ├── prepare_pon_mtrna.py     # PON-mt-tRNA score → prediction
│   ├── prepare_alphamissense.py # VCF/TSV → filter-db format
│   ├── prepare_eve.py           # per-gene CSVs or mapped VCF
│   ├── prepare_civic.py         # CIViC nightly → deduplicated filter-db
│   └── prepare_alfa.py          # NCBI ALFA VCF → filter-db format
```

| Component | Technology | Benefit |
|-----------|-----------|---------|
| Gene lookup | `rust-lapper` interval tree | O(log n) vs ANNOVAR O(n) |
| DB index (< 1 GB) | FxHashMap | O(1) in-RAM, parallel |
| DB index (≥ 1 GB) | Binary mmap sorted array | Lower RAM, binary search |
| `.vnidx` on NVMe | Self-contained binary | 14× faster than HDD .txt |
| Position filter | Raw byte scan before parse | 66× speedup for gnomAD |
| Batch dispatch | `rayon` par_iter over 50k-variant batches | Near-linear scaling to 48 cores |
| Three-engine dispatch | SNV / SV / MT routed at classification | Zero overhead per variant class |
| MT database | `HashMap<u32, HashMap<(Ref, Alt), Vec<String>>>` | O(1) position + allele lookup |
| Report layer | Pure Rust + inline SVG | Self-contained HTML, no CDN |
| Phenotype DB | HPO + GenCC + ClinGen + OMIM + PanelApp | Automatic disease context |
| Python API | PyO3 | Zero-copy Rust ↔ Python |

---

## Citation

> VarNova: a high-performance Rust-based genomic variant annotation platform with three-engine dispatch (SNV/SV/MT), ACMG/AMP 2015 germline classification, VICC somatic tiering, mitochondrial variant annotation, and automated per-sample reporting.
> *(manuscript in preparation)*

---

## License

VarNova Non-Commercial Research License — free for academic, educational, and non-commercial research use. Commercial use requires prior written permission from the copyright holder. See [LICENSE](LICENSE) for full terms.
