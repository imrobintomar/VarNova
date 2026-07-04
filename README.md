# VarNova

<div align="center">

<img src="docs/assets/varnova_logo.svg" width="180"/>

### A Unified Genomic Variant Interpretation Framework for High-Performance Annotation of Small Variants, Structural Variants, and Mitochondrial Variants

[![Rust](https://img.shields.io/badge/Rust-Edition%202021-orange.svg)]()
[![License](https://img.shields.io/badge/License-MIT-blue.svg)]()
[![Platform](https://img.shields.io/badge/Platform-Linux%20%7C%20macOS%20%7C%20Windows-green.svg)]()
[![Status](https://img.shields.io/badge/Status-Active%20Development-success.svg)]()

</div>

---

# Overview

**VarNova** is a next-generation genomic variant interpretation framework designed to unify **small variant (SNV/Indel), structural variant (SV), and mitochondrial variant (mtDNA)** annotation within a single high-performance architecture.

Unlike conventional annotation software that processes every variant using the same workflow, VarNova first **classifies variants by type** and routes them to specialised annotation engines optimised for their biological characteristics. Each engine integrates dedicated reference databases, annotation algorithms, and clinical interpretation guidelines before producing a unified set of annotation and reporting outputs.

The framework combines modern software engineering with current clinical genomics standards to support both research and diagnostic workflows, ranging from individual exomes to population-scale sequencing projects.

---

# Why VarNova?

Current genomic annotation workflows frequently require multiple independent tools to analyse different classes of genomic variation.

For example:

| Variant Type | Typical Workflow |
|--------------|-----------------|
| SNVs / Indels | ANNOVAR, VEP, SnpEff |
| Structural Variants | AnnotSV, SVScore, ClinGen Dosage |
| Mitochondrial Variants | MITOMAP, HmtDB, HaploGrep |
| Germline Interpretation | InterVar |
| Somatic Interpretation | VICC / AMP tools |
| Reporting | Custom scripts |

As a result, researchers often build complex pipelines involving multiple software packages, database formats, scripting languages, and intermediate files.

VarNova was designed to eliminate this fragmentation.

Instead of multiple disconnected tools, VarNova provides a **single modular framework** capable of handling multiple variant classes through specialised annotation engines while producing consistent, reproducible outputs.

---

# Design Philosophy

VarNova was developed around five core principles.

## 1. Unified Variant Interpretation

All genomic variant classes are processed within a common framework while preserving specialised algorithms for each variant type.

Rather than forcing every variant through the same annotation workflow, VarNova dispatches variants to dedicated annotation engines.

---

## 2. Clinical-Grade Annotation

VarNova integrates current clinical interpretation standards, including:

- ACMG/AMP germline classification
- AMP/ASCO/CAP (VICC) somatic interpretation
- HGVS-compliant nomenclature
- Population allele frequencies
- Functional prediction algorithms
- Clinical evidence databases

---

## 3. Performance First

The framework is implemented entirely in Rust using:

- Lock-free parallel processing
- Memory-mapped binary databases
- Cache-efficient indexing
- Zero-copy parsing where possible
- Streaming annotation architecture

These design choices allow efficient annotation of large genomic datasets while maintaining modest memory requirements.

---

## 4. Reproducibility

Every annotation is designed to be reproducible.

VarNova records:

- database versions
- software versions
- reference genome
- annotation parameters
- provenance of integrated annotations

This ensures analyses can be reproduced across computational environments.

---

## 5. Modular Architecture

Each annotation engine is developed independently while sharing a common annotation framework.

New databases, prediction models, or interpretation modules can be incorporated without modifying the overall architecture.

---

# Unified Annotation Architecture

VarNova is built around a **variant-type–aware dispatch architecture**.

Instead of processing every genomic variant identically, the framework first determines the biological class of each variant before routing it to a specialized annotation engine.

```text
                         Input VCF/BCF
                               │
                               ▼
                    Variant Classification
                               │
        ┌──────────────────────┼──────────────────────┐
        │                      │                      │
        ▼                      ▼                      ▼
   SNV / Indel            Structural Variant      Mitochondrial Variant
      Engine                    Engine                 Engine
        │                         │                      │
        │                         │                      │
        ├──────────────┐          │          ┌───────────┤
        ▼              ▼          ▼          ▼
    HGVS Engine    ACMG Engine   SV Databases   mtDNA Databases
        │              │          │              │
        └──────────────┴──────────┴──────────────┘
                               │
                               ▼
                  Unified Annotation Framework
                               │
                               ▼
                Reporting & Clinical Interpretation
                               │
     ┌─────────────┬──────────────┬──────────────┬─────────────┐
     ▼             ▼              ▼              ▼
   SNV TSV      SV TSV         MT TSV      JSON / HTML Reports
```

This architecture enables each variant class to be analyzed using methods and databases specifically designed for its biological properties while maintaining a consistent output structure.

---

# Core Components

## SNV / Indel Annotation Engine

The small variant engine performs comprehensive annotation of single nucleotide variants and short insertions/deletions.

Major capabilities include:

- RefSeq transcript annotation
- MANE transcript prioritization
- HGVS cDNA and protein nomenclature
- Functional consequence prediction
- Multi-transcript annotation
- Population allele frequencies
- Clinical significance integration
- ACMG/AMP germline classification
- Somatic interpretation
- Gene constraint metrics
- Protein domain annotation

---

## Structural Variant Engine

The structural variant engine is designed for interval-based genomic variation.

Supported variant classes include:

- Deletions (DEL)
- Duplications (DUP)
- Insertions (INS)
- Inversions (INV)
- Breakends (BND)
- Copy Number Variants (CNV)

The engine evaluates:

- affected genes
- exon disruption
- complete gene deletions
- fusion candidates
- dosage-sensitive genes
- structural variant population frequencies
- structural variant clinical databases

---

## Mitochondrial Variant Engine

Dedicated mitochondrial analysis includes:

- mitochondrial gene annotation
- mitochondrial HGVS nomenclature
- heteroplasmy estimation
- MITOMAP integration
- HmtDB annotation
- ClinVar mitochondrial variants
- mitochondrial population frequencies
- haplogroup marker annotation

---

## Clinical Interpretation Layer

VarNova integrates multiple evidence sources to support clinical interpretation.

### Germline Interpretation

Based on ACMG/AMP recommendations including:

- PVS1
- PS1
- PM2
- PM4
- PM5
- PP2
- PP3
- BA1
- BS1
- BP1
- BP4
- BP7

using the Tavtigian Bayesian point framework together with current ClinGen Sequence Variant Interpretation recommendations where applicable.

### Somatic Interpretation

VarNova additionally supports:

- AMP/ASCO/CAP
- VICC evidence framework
- oncogenicity classification
- cancer-specific evidence integration

---
# Supported Annotation Databases

VarNova integrates multiple public and curated genomic resources through a unified database framework.

| Category | Databases |
|----------|-----------|
| Gene Models | RefSeq, MANE Select |
| Population Frequencies | gnomAD Exomes, gnomAD Genomes, gnomAD-SV, gnomAD-mtDNA |
| Clinical Databases | ClinVar, ClinGen Dosage Sensitivity, MITOMAP |
| Functional Prediction | dbNSFP, REVEL, AlphaMissense*, CADD*, SpliceAI* |
| Constraint Metrics | gnomAD Constraint Metrics |
| Structural Variant Resources | DGV, dbVar, ClinGen SV |
| Mitochondrial Resources | MITOMAP, HmtDB |
| Disease Annotation | OMIM*, HPO*, Gene-Disease Associations* |

*Optional databases.

---

# Performance

VarNova was designed for population-scale genomic analysis while maintaining modest hardware requirements.

## Benchmark Design

Performance comparisons are performed under identical computational conditions using:

- Same hardware
- Same operating system
- Same reference genome
- Same input variants
- Same thread configuration
- Same transcript database where applicable

Comparisons include

- VarNova
- ANNOVAR
- Ensembl VEP
- SnpEff

---

## Performance Evaluation

Primary benchmark

Dataset:

- Genome in a Bottle (GIAB)
- HG001–HG007 benchmark callsets
- Approximately 28 million real variants

Metrics:

- Runtime
- Throughput (variants/sec)
- Peak RAM
- CPU utilization
- Speedup

---

## Scalability Evaluation

VarNova scalability is evaluated independently on

- 1 million variants
- 10 million variants
- 50 million variants
- 100 million variants

to demonstrate

- linear runtime
- stable throughput
- predictable memory usage

---

# Biological Validation

Biological concordance is evaluated independently from computational performance.

Validation dataset:

- ClinVar
- 95,599 curated pathogenic and likely pathogenic variants

Metrics include

- Gene concordance
- Transcript concordance
- HGVS.c concordance
- HGVS.p concordance
- Protein-changing HGVS.p concordance

Independent robustness is additionally evaluated using GIAB HG001–HG007 benchmark genomes.

---

# Installation

## Build from source

```bash
git clone https://github.com/your-org/VarNova.git

cd VarNova

cargo build --release
```

Executable:

```bash
target/release/varnova
```

---

## Python Package

```bash
pip install varnova
```

Python bindings expose the annotation engine for workflow integration and downstream analyses.

---

# Database Management

VarNova includes an integrated database management framework.

Install required annotation databases

```bash
varnova db install core
```

Install optional databases

```bash
varnova db install clinical

varnova db install sv

varnova db install mt
```

Verify installed databases

```bash
varnova db verify
```

Check versions

```bash
Varnova DB status
```

Update databases

```bash
varnova db update
```

---

# Quick Start

Small variant annotation

```bash
varnova table \
    -i sample.vcf.gz \
    --assembly hg38 \
    --gene-db humandb/hg38_refGene.txt \
    --out-dir results/
```

Complete clinical annotation

```bash
varnova table \
    -i sample.vcf.gz \
    --assembly hg38 \
    --acmg \
    --clinvar \
    --gnomad \
    --dbnsfp \
    --out-dir results/
```

Structural variant annotation

```bash
varnova table \
    -i sample.sv.vcf.gz \
    --sv \
    --out-dir results/
```

Mitochondrial variant annotation

```bash
varnova table \
    -i sample.mt.vcf.gz \
    --mt \
    --out-dir results/
```

---

# Output Files

A single input VCF may produce multiple coordinated outputs.

```
sample.vcf.gz
      │
      ▼

sample_varnova_hg38_snv.tsv

sample_varnova_hg38_sv.tsv

sample_varnova_hg38_mt.tsv

sample.summary.json

sample.statistics.txt

sample.report.html
```

---

## SNV Annotation

Includes

- gene annotation
- transcript annotation
- HGVS
- ClinVar
- ACMG
- population frequencies
- functional prediction

---

## Structural Variant Annotation

Includes

- affected genes
- exon disruption
- complete gene deletions
- dosage sensitivity
- structural variant frequencies
- ClinGen annotation

---

## Mitochondrial Annotation

Includes

- mitochondrial genes
- heteroplasmy
- mitochondrial HGVS
- MITOMAP
- HmtDB
- ClinVar mtDNA

---

# Python API

```python
from varnova import annotate

result = annotate(
    input="sample.vcf.gz",
    assembly="hg38"
)

print(result.summary())
```

Example:

```python
from varnova import VariantAnnotator

annotator = VariantAnnotator()

results = annotator.annotate(
    "sample.vcf.gz"
)
```

---

# Repository Structure

```
VarNova/

├── crates/
│   ├── varnova-core
│   ├── varnova-anno
│   ├── varnova-io
│   ├── varnova-db
│   ├── varnova-filter
│   └── varnova-cli
│
├── benchmark/
│
├── scripts/
│
├── examples/
│
├── docs/
│
├── tests/
│
└── python/
```

---

# Benchmark Repository

All benchmarking scripts, datasets, metadata, and manuscript tables are provided separately to ensure complete reproducibility.

Repository contents include

- benchmark scripts
- software versions
- hardware information
- raw outputs
- processed tables
- figure-ready CSV files
- manuscript tables

Every number reported in the manuscript can be reproduced directly from the benchmark repository.

---

# Documentation

Documentation includes

- User Guide
- Installation Guide
- Database Preparation
- API Documentation
- Benchmark Methodology
- Clinical Interpretation Guide
- Developer Documentation

---

# Roadmap

## Current Release

- SNV annotation
- Structural variant annotation
- Mitochondrial annotation
- HGVS generation
- ACMG interpretation
- VICC interpretation
- Unified reporting
- Python API

---

## Upcoming

- Plugin SDK
- Cloud execution
- REST API
- Workflow templates
- Annotation caching

---

## Future Directions

- Graph genome support
- Pangenome annotation
- Long-read optimization
- Distributed annotation engine
- Federated clinical annotation

---

# Contributing

Contributions are welcome.

We encourage

- bug reports
- feature requests
- pull requests
- benchmark datasets
- database integrations
- documentation improvements

Please read the contribution guidelines before submitting changes.

---

# Citation

If you use VarNova in published work, please cite:

```
Robin Tomar et al.

VarNova:
A Unified Genomic Variant Interpretation Framework for
High-Performance Annotation of Small Variants,
Structural Variants and Mitochondrial Variants.

(Manuscript in preparation)
```

---

# License

VarNova is released under the MIT License.

See the LICENSE file for details.

---

# Acknowledgements

VarNova builds upon publicly available genomic resources, including

- NCBI RefSeq
- ClinVar
- ClinGen
- Genome in a Bottle (GIAB)
- gnomAD
- dbNSFP
- MITOMAP
- HmtDB
- Ensembl
- HGVS
- ACMG/AMP
- AMP/ASCO/CAP

We gratefully acknowledge the maintainers of these community resources.

---

<div align="center">

**VarNova**

*Fast • Modular • Reproducible • Clinically Interpretable*

</div>
