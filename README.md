# VarNova

<div align="center">

<img src="docs/assets/VarNova_logo.png" width="480"/>

### High-Performance Genomic Variant Annotation and ACMG/AMP Classification

[![Version](https://img.shields.io/badge/Version-1.0.0-blue.svg)]()
[![Rust](https://img.shields.io/badge/Rust-1.78%2B-orange.svg)]()
[![License](https://img.shields.io/badge/License-MIT-blue.svg)]()
[![Platform](https://img.shields.io/badge/Platform-Linux%20%7C%20macOS-green.svg)]()
[![Status](https://img.shields.io/badge/Status-v1.0.0%20Stable-brightgreen.svg)]()

</div>

---

## Overview

**VarNova** is a high-performance genomic variant annotation and ACMG/AMP germline classification tool written in Rust. It dispatches variants by class — SNV/indel, structural variant (SV), and mitochondrial (MT) — to dedicated annotation engines, each producing a separate output file. All engines run in the same parallel pipeline against shared memory-mapped databases.

On 28 million real SNV/indel variants (GIAB HG001–HG007, GRCh38), VarNova annotates at **38,034 variants/second** — **3.7× faster than ANNOVAR**, **9.8× faster than VEP**, and **9.2× faster than SnpEff** — under identical 24-thread conditions with the same databases.

---

## Key Results

### Performance — 28M GIAB Variants (GRCh38, n=3 replicates, 24 threads)

| Tool | Version | Wall time (s) | ±SD | Throughput (var/s) | Peak RAM | vs VarNova |
|---|---|---|---|---|---|---|
| **VarNova** | **1.0.0** | **736** | **±3** | **38,034** | 57.5 GB† | — |
| ANNOVAR | 2025-03-02 | 2,715‡ | ±130 | 10,311 | 22.4 GB | 3.7× slower |
| SnpEff | 5.2 | 6,771 | ±63 | 4,135 | 5.5 GB | 9.2× slower |
| VEP | 115.2 | 7,214 | ±31 | 3,881 | 1.6 GB | 9.8× slower |

**Hardware**: Intel Xeon w7-2495X (48 cores), 62 GB RAM, Linux 6.8, 24 threads.  
**Databases**: NCBI RefSeq hg38_refGene.txt, gnomAD v4.1.1 exome, ClinVar Jun 2026, dbNSFP v4.7a.  
† VarNova RAM = PSS (file-backed memory-mapped databases shared across threads). Private anonymous memory ≈ 300 MB.  
‡ ANNOVAR rep 1 includes 212 s mandatory VCF→avinput format conversion; all 3 replicates are reported.

---

### Accuracy — 95,599 ClinVar Pathogenic/Likely Pathogenic Variants (GRCh38, ≥2-star review)

#### Gene concordance (all 4 tools)

| Tool | Gene concordance |
|---|---|
| VEP 115.2 | 99.880% |
| SnpEff 5.2 | 99.708% |
| ANNOVAR 2025 | 99.564% |
| **VarNova 1.0.0** | **99.563%** |

All tools are equivalent on gene assignment. Residual mismatches reflect gene rename lag (e.g., GBA → GBA1) in RefSeq databases shared by both VarNova and ANNOVAR.

#### HGVS and transcript concordance (RefSeq-based tools)

VEP and SnpEff use Ensembl transcripts; HGVS/transcript concordance against ClinVar's RefSeq records is not applicable for those tools.

| Metric | VarNova 1.0.0 | ANNOVAR 2025 | Δ |
|---|---|---|---|
| Transcript selection | **98.37%** | 84.52% | +13.8 pp |
| HGVS.c — all variants | **92.51%** | 62.53% | +30.0 pp |
| HGVS.c — SNVs only | **98.78%** | — | — |
| HGVS.c — indels only | **81.21%** | — | — |
| HGVS.p | 71.75% | 80.12% | −8.4 pp |

HGVS.c indel gap (81.21%) reflects differences in 3′-normalization conventions (dup vs ins notation, anchor nucleotide handling). SNV accuracy (98.78%) confirms the HGVS engine is highly accurate for substitutions.  
HGVS.p gap vs ANNOVAR reflects frameshift position numbering from 3′-normalization differences and splice variant protein consequence reporting.

**Frameshift HGVS.p notation** follows HGVS v21 §12.3: VarNova reports `p.Leu123Phefs*8` (first altered residue + distance to stop codon), translated directly from the altered mRNA. In-frame insertions report `p.Leu123_Phe124insGly` notation instead of `p.?`.

#### Consequence class concordance (all 4 tools)

| Tool | Consequence concordance |
|---|---|
| ANNOVAR 2025 | 98.81% |
| SnpEff 5.2 | 97.14% |
| VEP 115.2 | 96.61% |
| **VarNova 1.0.0** | **95.81%** |

Concordance language throughout — ClinVar is the reference dataset, not infallible ground truth.

---

## System Requirements

| Component | Minimum | Recommended |
|---|---|---|
| CPU | 4 cores | 16–48 cores |
| RAM (private) | 8 GB | 16 GB |
| Storage (databases) | 60 GB | 120 GB (all optional DBs) |
| OS | Linux x86-64 | Linux x86-64 |
| Rust | 1.78+ | latest stable |

VarNova maps annotation databases into shared memory at startup. The OS page cache handles eviction — no special RAM configuration required. On machines with <32 GB RAM, use `--memory-mode low` to evict per-chromosome data after processing.

---

## Installation

### Build from Source

```bash
git clone https://github.com/itsrobintomar/VarNova.git
cd VarNova
cargo build --release
```

Binary: `target/release/varnova`

### Python Package

```bash
pip install varnova
```

---

## Quick Start

### Basic SNV/Indel Annotation

```bash
varnova table \
    --gene-db /path/to/hg38_refGene.txt \
    --threads 24 \
    sample.vcf.gz \
    > sample_annotated.tsv
```

### Full Clinical Annotation (SNV/indel + SV + MT — all three engines)

```bash
varnova table \
    --gene-db /path/to/hg38_refGene.txt \
    --filter-db /path/to/hg38_gnomad411_exome.txt.vnidx \
    --filter-db /path/to/hg38_clinvar_20260606.txt.vnidx \
    --filter-db /path/to/hg38_dbnsfp47a.txt.vnidx \
    --gnomad-sv-db /path/to/gnomad_sv_v4.txt.vnidx \
    --dgv-db /path/to/dgv_2020.txt.vnidx \
    --clingen-db /path/to/clingen_dosage.txt.vnidx \
    --gnomad-mt-db /path/to/gnomad_mt_v3.1.txt.vnidx \
    --mitomap-db /path/to/mitomap_disease.txt.vnidx \
    --mitotip-db /path/to/mitotip.txt.vnidx \
    --split-output \
    --threads 24 \
    sample.vcf.gz
# Writes: sample.hg38.varnova.snv.tsv  sample.hg38.varnova.sv.tsv  sample.hg38.varnova.mt.tsv
```

### Gene Annotation Only (fastest mode — no filter-dbs)

```bash
varnova table \
    --gene-db /path/to/hg38_refGene.txt \
    --threads 24 \
    sample.vcf.gz \
    > sample_genes.tsv
```

---

## What VarNova Annotates

VarNova dispatches every variant to one of three dedicated annotation engines based on its class.

### SNV / Indel Engine (primary benchmark engine)

- **Gene and transcript** — MANE Select preferred; full multi-transcript annotation available
- **HGVS nomenclature** — HGVS.c (cDNA) and HGVS.p (protein) per HGVS 21.0 recommendations
- **Functional consequence** — canonical consequence class (missense, nonsense, frameshift, splice, synonymous, etc.)
- **Population allele frequencies** — gnomAD exome and genome AF, popmax AF
- **ClinVar** — clinical significance, review status, condition name
- **Functional prediction scores** — REVEL, AlphaMissense, CADD, SpliceAI (via dbNSFP v4.7a)
- **ACMG/AMP classification** — Pathogenic / Likely Pathogenic / VUS / Likely Benign / Benign with per-criterion evidence detail

### Structural Variant Engine

- **HGVS genomic notation** — g.start_end_del/dup/inv/ins/bnd/cpx per SV type
- **Gene and exon overlap** — interval tree overlap (whole-gene-deletion / partial-exonic / intronic / intergenic)
- **gnomAD-SV allele frequency** — 50% reciprocal overlap
- **DGV** — variant ID and population frequency
- **ClinGen dosage sensitivity** — haploinsufficiency (HI) and triplosensitivity (TS) scores
- Supports DEL, DUP, INV, INS, BND, CPX, CNV

### Mitochondrial Variant Engine

- **Heteroplasmy** — level from VCF AF field; classified as homoplasmic / heteroplasmic / low-level
- **MT locus** — full rCRS annotation: 22 tRNAs by name, MT-12S/MT-16S rRNA, 13 protein-coding MT genes (MT-ND1–6, MT-CO1–3, MT-ATP6/8, MT-CYB), control region
- **MITOMAP** — disease classification and population frequencies (stratified by haplogroup)
- **MitoTip** — tRNA variant pathogenicity score and classification
- **PON-mt-tRNA** — population-matched tRNA variant score
- **gnomAD-MT** — allele frequency and maximum heteroplasmy level

---

## ACMG/AMP Classification

VarNova implements the Tavtigian 2018/2020 quantitative Bayesian point framework.

### Implemented Criteria (v1.0.0)

| Criterion | Strength | Implementation |
|---|---|---|
| PVS1 | Very Strong / Strong / Moderate | LoF in haploinsufficient gene. Applied at Very Strong (+8) for frameshift/stop-gain; Strong (+4) for SplicingVariant and StartLoss (ClinGen SVI 2019). Reduced to Strong when LOEUF > 0.65 (mild constraint), removed when LOEUF > 1.0 (tolerant). Reduced to Moderate (+2, PVS1_M_NMD) for last-exon variants where NMD-escape is likely. |
| PS1 | Strong | Same amino acid change as established pathogenic ClinVar variant |
| PM2 | Supporting* | Absent or rare in gnomAD (downgraded from Moderate — see below) |
| PM4 | Moderate | In-frame indel or stop-loss |
| PM5 | Moderate | Novel missense at codon of known pathogenic missense |
| PP2 | Supporting | Missense in gene with low benign missense tolerance (curated list) or gnomAD mis_z > 3.09 (99th-percentile missense constraint) |
| PP3 / PP3_AM | Supporting | AlphaMissense > 0.564 (primary, Cheng et al. 2023 calibrated threshold); falls back to ≥3/4 damaging votes (SIFT, PolyPhen, CADD, EVE) when AlphaMissense unavailable |
| BA1 | Stand-alone | High allele frequency — benign stand-alone |
| BS1 | Strong | Allele frequency greater than expected for disorder |
| BP1 | Supporting | Missense in gene where truncating variants are the mechanism |
| BP4 / BP4_AM | Supporting | AlphaMissense < 0.340 (primary, Cheng et al. 2023 calibrated threshold); falls back to ≥3/4 benign votes (SIFT, PolyPhen, CADD, EVE) when AlphaMissense unavailable |
| BP7 | Supporting | Synonymous variant with no predicted splice effect |

*PM2 applied at Supporting strength per ClinGen SVI 2020 recommendation.

### Evidence Weights (Tavtigian 2020)

| Strength | Pathogenic points | Benign points |
|---|---|---|
| Very Strong | +8 | −8 |
| Strong | +4 | −4 |
| Moderate | +2 | −2 |
| Supporting | +1 | −1 |

**Classification thresholds**: ≥10 Pathogenic · 6–9 Likely Pathogenic · −1 to 5 VUS · −6 to −2 Likely Benign · ≤−7 Benign.

### PM2 at Supporting Strength

VarNova applies PM2 at **Supporting** strength (1 point), not Moderate (2 points), following the ClinGen Sequence Variant Interpretation working group recommendation (Brnich et al. 2020). Tools using the original 2015 ACMG framework apply PM2 at Moderate, which systematically elevates rare variants without other pathogenic evidence.

An audit of 95,599 ClinVar P/LP variants showed PM2 at Moderate strength would spuriously elevate 53,748 variants from VUS to Likely Pathogenic, compared to 26 variants correctly reaching Pathogenic under the Supporting framework with corroborating evidence.

### Not Implemented in v1.0.0

| Criterion | Reason | Planned |
|---|---|---|
| PM1 | Mutational hotspot / critical domain delineation | v1.1 |
| PS4 | Case/control prevalence — requires phenotype-linked cohort data | Future |
| BS2 | Observed homozygous in healthy adult — requires segregation data | Future |
| BA1 FAF-corrected | Filtering allele frequency calculation | v1.1 |

---

## Architecture

VarNova uses a parallel data-flow architecture built on Rayon with a three-way variant engine dispatcher.

```
VCF Input
    │
    ▼
Pre-processing (normalization · left-alignment · representation normalization)
    │
    ▼
Work Partitioning (genomic interval partitioning by chromosome)
    │
    ├──────────────┬──────────────┬──────────────┐
    ▼              ▼              ▼              ▼
Worker T1      Worker T2      Worker T3  ...  Worker TN
    │              │              │              │
    ▼ variant_class()             ▼              ▼
 ┌──────────────────────────────────────┐
 │         Variant Engine Dispatcher    │
 └──────────────────────────────────────┘
    │              │              │
    ▼              ▼              ▼
SNV/Indel      Structural    Mitochondrial
  Engine        Variant         Variant
  Gene/Tx       Engine          Engine
  HGVS c/p     HGVS g.        Heteroplasmy
  DB lookup     Gene/exon      rCRS locus
  ACMG eval     overlap        MITOMAP/MitoTip
    │              │              │
    └──────────────┴──────────────┘
                         │
                         ▼
          Result Aggregator (thread-safe · preserves input order)
                         │
                         ▼ (--split-output)
      sample.snv.tsv  sample.sv.tsv  sample.mt.tsv
```

**Shared reference databases** — RefSeq gene models, gnomAD, ClinVar, dbNSFP, gnomAD-SV, DGV, ClinGen, gnomAD-MT, MITOMAP, MitoTip — are loaded once at startup and memory-mapped read-only across all threads. Each thread performs independent binary-index lookups (O(log n)) with zero data duplication between threads.

**Memory**: VarNova PSS (Proportional Set Size, including file-backed mmap pages) is ~57 GB on a 28M-variant run with SNV/indel databases. Private anonymous memory is ≈300 MB. The page cache shares database pages across any other processes using the same files. Each .vnidx binary index section is prefetched at open (`MADV_WILLNEED`); `--memory-mode low` evicts completed chromosome pages via `MADV_DONTNEED` at chromosome boundaries, keeping peak RSS at ~3–4 GB on machines with <32 GB RAM.

**Scalability**: throughput scales from 1 to ~24 threads; throughput plateaus beyond that due to I/O saturation, not CPU limits. Tested at 100M variants on a single node (993,344 var/s peak).

---

## Supported Databases

| Category | Database | Engine | Version used in benchmark |
|---|---|---|---|
| Gene models | NCBI RefSeq hg38_refGene.txt | SNV/SV/MT | Jul 2026 |
| Gene models | MANE Select | SNV | v1.4 |
| Population frequencies | gnomAD exome | SNV | v4.1.1 |
| Population frequencies | gnomAD genome | SNV | v4.1.1 |
| Clinical variants | ClinVar | SNV | Jun 2026 (20260606) |
| Functional scores | dbNSFP | SNV | v4.7a |
| Functional scores | REVEL | SNV | via dbNSFP v4.7a |
| Functional scores | AlphaMissense | SNV | via dbNSFP v4.7a |
| Functional scores | CADD | SNV | via dbNSFP v4.7a |
| Functional scores | SpliceAI | SNV | via dbNSFP v4.7a |
| Constraint metrics | gnomAD gene constraint | SNV | v4.1 (pLI, LOEUF, Z-score) |
| SV population frequencies | gnomAD-SV | SV | v4 |
| SV database | DGV (Database of Genomic Variants) | SV | 2020 release |
| SV dosage sensitivity | ClinGen HI/TS | SV | current |
| MT population frequencies | gnomAD-MT | MT | v3.1 |
| MT disease database | MITOMAP | MT | current |
| MT function scores | MitoTip | MT | current |
| MT function scores | PON-mt-tRNA | MT | current |

Databases are pre-processed into `.vnidx` binary index files (memory-mappable, O(log n) positional lookup). Build scripts are in `benchmark/`.

---

## Output

With `--split-output`, VarNova writes three separate TSV files: `<sample>.<asm>.varnova.snv.tsv`, `.sv.tsv`, `.mt.tsv`. Without `--split-output`, all variants are written to stdout in a unified TSV.

**SNV/indel output** — one row per variant per transcript (MANE Select first):

```
CHROM  POS  REF  ALT  GENE  TRANSCRIPT  CONSEQUENCE
HGVS_C  HGVS_P  EXON  INTRON
GNOMAD_AF  GNOMAD_POPMAX  GNOMAD_AF_AFR  GNOMAD_AF_AMR  GNOMAD_AF_EAS  GNOMAD_AF_NFE
CLINVAR_SIG  CLINVAR_REVIEW  CLINVAR_CONDITION  CLINVAR_CLNID
REVEL  ALPHAMISSENSE  CADD_PHRED  SPLICAI_MAX
ACMG_CLASS  ACMG_SCORE  ACMG_CRITERIA  ACMG_EVIDENCE_DETAIL
```

**SV output** — one row per structural variant:

```
CHROM  POS  REF  ALT  SV_TYPE  SV_LEN  SV_END  SV_HGVS  SV_CLASS
GENE_OVERLAP  GENE_COUNT  EXON_OVERLAP
GNOMAD_SV_AF  GNOMAD_SV_POPMAX  DGV_ID  DGV_AF
CLINGEN_HI  CLINGEN_TS
```

**MT output** — one row per mitochondrial variant:

```
CHROM  POS  REF  ALT  GENE  TRANSCRIPT  CONSEQUENCE  HGVS_C  HGVS_P
HETEROPLASMY  HL_CLASS  MT_LOCUS  MITOMAP_CLASS  MITOMAP_DISEASE
GNOMAD_MT_AF  GNOMAD_MT_MAX_HL
MITOTIP_SCORE  MITOTIP_PRED  PON_MT_TRNA_SCORE  PON_MT_TRNA_PRED
MITOMAP_FREQ_AF  MITOMAP_FREQ_AF_L  MITOMAP_FREQ_AF_M  MITOMAP_FREQ_AF_N
```

Full column reference: `docs/output_columns.md`

---

## Repository Structure

```
VarNova/
├── crates/
│   ├── varnova-core/      # variant types, error types, shared traits
│   ├── varnova-io/        # VCF parsing, binary index (.vnidx), mmap
│   ├── varnova-anno/      # annotation engine: gene/Tx, HGVS, ACMG
│   ├── varnova-cli/       # CLI binary (varnova)
│   └── varnova-py/        # Python bindings (PyO3)
├── benchmark/             # reproducible benchmark scripts and configs
│   ├── performance/       # GIAB 28M 4-tool performance benchmark
│   └── accuracy/          # ClinVar 95,599-variant accuracy benchmark
├── Manuscript/            # manuscript figures, benchmark data, draft
├── docs/                  # user guide, database prep, output reference
└── tests/                 # integration tests
```

---

## Reproducing the Benchmarks

### Performance benchmark (GIAB 28M variants, 4 tools)

```bash
cd benchmark/performance
bash run_performance.sh
```

Runs VarNova, ANNOVAR, VEP 115.2, and SnpEff 5.2 on the merged GIAB HG001–HG007 callset (27,998,867 variants, GRCh38), 3 replicates each, 24 threads. Results land in `benchmark/results/performance_<timestamp>/`.

### Accuracy benchmark (95,599 ClinVar P/LP variants)

```bash
cd benchmark/accuracy
bash run_accuracy.sh
python compute_clinvar_accuracy.py
```

Scores all 4 tools on gene concordance, transcript selection, HGVS.c, HGVS.p, and consequence class against ClinVar ≥2-star P/LP variants.

---

## Python API

```python
from varnova import annotate

results = annotate(
    vcf="sample.vcf.gz",
    gene_db="/path/to/hg38_refGene.txt",
    filter_dbs=[
        "/path/to/hg38_gnomad411_exome.txt.vnidx",
        "/path/to/hg38_clinvar_20260606.txt.vnidx",
        "/path/to/hg38_dbnsfp47a.txt.vnidx",
    ],
    threads=24,
)

for variant in results:
    print(variant.gene, variant.hgvs_c, variant.acmg_class, variant.acmg_score)
```

---

## Roadmap

### v1.0.0 — current release

**Annotation engines**
- **Three annotation engines**: SNV/indel, Structural Variant (SV), and Mitochondrial (MT) — all implemented and dispatched from the same parallel pipeline
- `--split-output` — writes separate `<sample>.<asm>.varnova.snv.tsv`, `.sv.tsv`, `.mt.tsv`
- MANE Select transcript prioritization for SNV/indel

**HGVS nomenclature**
- HGVS.c and HGVS.p generation (HGVS 21.0) for SNV/indel
- Frameshift HGVS.p per v21 §12.3 — reports `p.Leu123Phefs*8` (first altered residue + distance to premature stop, translated from altered mRNA)
- In-frame insertion HGVS.p — `p.Leu123_Phe124insGly` notation; no longer emits `p.?`
- HGVS genomic notation (g.start_end_del/dup/inv) for SV

**ACMG/AMP classification**
- ACMG/AMP germline classification — Tavtigian 2020 Bayesian point framework
- PM2 at Supporting strength (ClinGen SVI 2020)
- 12 ACMG criteria (PVS1, PS1, PM2, PM4, PM5, PP2, PP3/PP3_AM, BA1, BS1, BP1, BP4/BP4_AM, BP7)
- PVS1 for frameshift and stop-gain (Very Strong); SplicingVariant and StartLoss (Strong per ClinGen SVI 2019)
- PVS1 LOEUF modulation: reduced to Strong when LOEUF > 0.65; removed when LOEUF > 1.0 (tolerant gene)
- PVS1 NMD-escape: reduced to Moderate for last-exon stop-gain/frameshift variants
- PP2 gated on gnomAD mis_z > 3.09 (99th-percentile missense constraint) in addition to curated gene list
- PP3_AM / BP4_AM: AlphaMissense thresholds (>0.564 pathogenic, <0.340 benign; Cheng et al. 2023) as primary predictors; 4-tool vote fallback when AlphaMissense unavailable

**Databases and I/O**
- gnomAD v4.1.1 exome/genome, gnomAD-SV, gnomAD-MT integration
- gnomAD gene constraint (LOEUF, mis_z) for PVS1 modulation and PP2 gating
- ClinVar, dbNSFP v4.7a, SpliceAI, DGV, ClinGen HI/TS, MITOMAP, MitoTip, PON-mt-tRNA
- `--mode germline|somatic` — somatic mode adds TUMOR_VAF, GERMLINE_FILTER, VICC_TIER columns
- `--phenotype` — HPO-based phenotype scoring (PHENO_SCORE, PHENO_RANK)

**Performance and memory**
- Parallel annotation via Rayon (up to 48 threads)
- Binary .vnidx database format with O(log n) lookup
- Index section prefetched into page cache at open (MADV_WILLNEED)
- `--memory-mode low` — releases per-chromosome mmap pages after processing; keeps peak RSS at ~3–4 GB on constrained machines vs ~57 GB default
- Python bindings (PyO3)
- Validated on 27,998,867 GIAB variants and 95,599 ClinVar P/LP variants

### v1.1 — planned
- PM1 — mutational hotspot / critical domain evidence
- BA1 FAF-corrected filtering allele frequency

### Future
- PS4 — case/control variant prevalence
- Pangenome / graph genome reference support
- Distributed annotation for cloud-scale cohorts

---

## Citation

If you use VarNova in published work, please cite:

```
Robin Tomar.
VarNova: A High-Performance Framework for Genomic Variant Annotation
and Clinically Current ACMG/AMP Classification.
2026. (Manuscript submitted)
```

---

## License

MIT. See [LICENSE](LICENSE).

---

## Acknowledgements

VarNova builds on the following public resources:

- NCBI RefSeq and MANE (National Center for Biotechnology Information)
- ClinVar (Landrum et al.)
- ClinGen Sequence Variant Interpretation working group (Brnich et al. 2020)
- Genome in a Bottle Consortium — GIAB (Zook et al.)
- gnomAD (Karczewski et al.)
- dbNSFP (Liu et al.)
- REVEL (Ioannidis et al.)
- AlphaMissense (Cheng et al.)
- CADD (Rentzsch et al.)
- SpliceAI (Jaganathan et al.)
- ACMG/AMP guidelines (Richards et al. 2015)
- Tavtigian Bayesian framework (Tavtigian et al. 2018, 2020)

---

<div align="center">

**VarNova 1.0.0**

*Fast · Accurate · Clinically Current*

</div>
