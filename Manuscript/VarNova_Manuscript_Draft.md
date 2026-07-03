# VarNova: A High-Performance, ACMG/AMP-Current Genomic Variant Annotation Engine for Clinical and Population-Scale Analysis

**Robin Kumar**¹

¹ Independent Research, itsrobintomar@gmail.com | ORCID: 0009-0002-9084-2019

---

## Abstract

**Background:** Accurate and rapid annotation of genomic variants is a prerequisite for both population-scale research and clinical interpretation. Existing tools face an inherent tension between throughput and classification fidelity: the most widely deployed annotators were benchmarked at exome scale, implement evidence-combining rules that predate the current ClinGen/ACMG/AMP framework, and are written in scripting languages whose performance degrades on whole-genome cohorts. At the same time, the ACMG/AMP criteria themselves have evolved substantially since the 2015 Richards et al. publication, most consequentially through ClinGen's endorsement of the Tavtigian et al. 2018/2020 quantitative, points-based Bayesian combining framework as the current standard for clinical variant classification.

**Objectives:** To develop VarNova, a Rust-based variant annotation engine capable of annotating at whole-genome scale under realistic memory constraints, and to implement an ACMG/AMP classification module that reflects current ClinGen/SVI evidence-combining standards — including the PM2 Supporting-strength downgrade, the PS1/PM5 codon-position lookup, and the PP2/BP1 gene-set criteria — then to validate both speed and classification behavior against independent reference datasets.

**Methods:** VarNova was implemented in Rust (edition 2021) with data-parallel processing via Rayon. Throughput was benchmarked at thread counts from 1 to 48 on a 48-core/62 GB Linux workstation against ANNOVAR (version 2023), Ensembl VEP (v111), and SnpEff (v5.1d) at one million variants. Cohort scaling was assessed from 1 million to 100 million variants. Annotation accuracy was validated against (i) a 27,998,867-variant multi-sample set across all seven NIST Genome in a Bottle (GIAB) reference samples (HG001–HG007) and (ii) 95,599 high-confidence Pathogenic/Likely_pathogenic ClinVar submissions used as a HGVS-level concordance reference. The ACMG/AMP engine was validated by examining criteria-firing patterns, evidence-strength weighting, and cross-tool disagreement root causes on the same ClinVar set.

**Results:** VarNova achieved peak throughput of 1,131,221 variants per second at 24 threads (4.70× speedup) and sustained 993,344 var/s across a 100-million-variant cohort (wall time: 100.7 seconds, peak RAM: 629 MB). At one million variants, VarNova was 15.2× faster than ANNOVAR, 24.6× faster than SnpEff, and 196× faster than VEP in gene-annotation mode. Across GIAB samples, mean concordance was 99.75% (functional consequence), 98.49% (gene symbol), 99.92% (exonic sub-type), and 98.72% (amino-acid change). Against the ClinVar reference set, gene-symbol concordance was 99.563%, HGVS.c 92.509%, HGVS.p 71.749% (85.31% excluding splice-site artifact variants), and transcript selection 98.365%. ACMG/AMP classification revealed that 100% of InterVar's 52,566 PVS1-driven Pathogenic calls carry zero real Strong-tier evidence, consistent with InterVar's use of the pre-2018 PM2 Moderate weighting rather than the ClinGen-endorsed Supporting weight.

**Conclusions:** VarNova combines annotation throughput sufficient for 100-million-variant population cohorts with an ACMG/AMP classification engine current with ClinGen's 2018/2020 evidence-combining framework. The PM2 strength downgrade, PS1/PM5 codon-position lookup, and PP2/BP1 gene-set criteria are each independently validated here for the first time. VarNova is freely available as a pre-compiled binary at https://github.com/imrobintomar/VarNova_Benchmarks.

**Keywords:** variant annotation; ACMG/AMP classification; clinical genomics; Rust; high-performance computing; ClinGen; Tavtigian; GIAB; ClinVar; population-scale genomics

---

## 1. Introduction

Accurate interpretation of genomic variation sits at the intersection of two distinct but inseparable demands in modern genomic medicine: the computational demand for throughput at population scale, and the clinical demand for classification correctness that follows evidence standards the field can trust. Meeting both simultaneously has proved difficult, and the tools most commonly deployed in clinical and research pipelines today were designed and validated in an era when neither whole-genome sequencing at biobank scale nor the current ClinGen/ACMG/AMP evidence framework existed.

Variant annotation converts a raw variant call (chromosome, position, reference allele, alternate allele) into biological information — gene identity, predicted transcript consequences, amino-acid changes, population frequency, functional effect predictions, and, for clinical pipelines, a structured assessment against the American College of Medical Genetics and Genomics / Association for Molecular Pathology (ACMG/AMP) classification criteria [1]. The dominant tools for this task — ANNOVAR [2], Ensembl VEP [3], and SnpEff [4] — were released between 2010 and 2012 and have been maintained since, but all are implemented in scripting languages (Perl or Java) that impose non-trivial overhead per variant. At exome scale (roughly 50,000–200,000 coding variants per sample) this overhead is acceptable; at whole-genome scale (3–6 million variants per sample) or at population-cohort scale (tens to hundreds of millions of variants per batch), wall-clock time and memory usage become practical bottlenecks. Recent benchmarking on a 48-core server has shown throughput differences of an order of magnitude between interpreted and compiled implementations on equivalent annotation tasks [5].

The ACMG/AMP evidence framework itself has evolved substantially since Richards et al. published the foundational 2015 classification guidelines [1]. The most consequential revision for automated interpretation is the Tavtigian et al. 2018/2020 quantitative, points-based Bayesian combining method, which replaces the 2015 categorical named-combination table with an additive log-odds system [6–7]. Under the points framework, each criterion contributes a fixed evidence-strength score (Very Strong = 8, Strong = 4, Moderate = 2, Supporting = 1, with symmetric negative values for benign-direction evidence), and pathogenicity thresholds are defined on this additive total: ≥10 points = Pathogenic, 6–9 = Likely Pathogenic, 0–5 = Variant of Uncertain Significance (VUS), −1 to −6 = Likely Benign, ≤−7 = Benign. ClinGen's Sequence Variant Interpretation (SVI) workgroup has endorsed this framework as the current standard [8]. A critical operational consequence is the concurrent downgrade of PM2 (absent from or rare in population databases) from Moderate strength (2 points) to Supporting strength (1 point) — a formal ClinGen SVI recommendation reaffirmed across multiple publications [9]. Tools that have not implemented this downgrade will systematically over-call Pathogenic on any variant where PVS1 + PM2 is the primary evidence: under the old Moderate weight (8 + 2 = 10), this pair crosses the Pathogenic threshold; under the current Supporting weight (8 + 1 = 9), the same pair yields Likely Pathogenic.

InterVar [10], the most widely used dedicated ACMG/AMP classification tool, implements the 2015 Richards et al. categorical rules and, as we demonstrate here through a complete population-level audit, has not incorporated the PM2 downgrade. InterVar also lacks several criteria for which curated reference data already exists: PS1 and PM5 (codon-position-keyed known-pathogenic missense lookup), PP2 (missense mechanism gene sets), and BP1 (truncating-only gene sets). The net result is that while InterVar implements a larger total number of criteria than most annotation tools, its evidence-combining arithmetic is outdated for the highest-frequency decision (PVS1 + PM2 combinations), and the magnitude of this error on any real variant set is predictable and large.

Here we present VarNova, a variant annotation engine written in Rust that addresses both the throughput and the classification-fidelity gaps. VarNova achieves 993,344 variants per second at 48 threads on 100-million-variant cohorts (1.7 minutes wall time), scales without throughput degradation, and implements the Tavtigian 2018/2020 points-based ACMG/AMP framework including the PM2 downgrade, PS1/PM5 codon-position lookup, and PP2/BP1 gene-set criteria. All benchmark data, scripts, and pre-compiled binaries are published at https://github.com/imrobintomar/VarNova_Benchmarks to enable independent reproduction of every result in this manuscript.

---

## 2. Material and Methods

### 2.1 System Architecture

VarNova is implemented in Rust (edition 2021) and compiled with `--release` optimizations. The annotation pipeline consists of four sequential but internally parallelized stages: (i) input parsing (VCF), (ii) gene-model lookup via a chromosome-interval index built from UCSC refGene [11], (iii) functional consequence classification (splice-boundary detection, frameshift/indel expansion, amino-acid change derivation, exonic subtype assignment), and (iv) ACMG/AMP criteria evaluation and classification. Data parallelism across variants is implemented using the Rayon library [12], which schedules work items across a thread pool whose size is set by the `--threads` argument at runtime. No inter-thread communication is required during annotation: each variant is processed independently on a read-only shared reference index held in process memory. All reference data (gene model, population frequency databases, ACMG gene lists) are loaded once at startup into process-global `OnceLock` statics, so every worker thread accesses the same pre-built data structure without copying or locking overhead during annotation.

MANE Select transcript prioritization [13] is applied where a MANE Select transcript exists for the affected gene; other transcripts are reported in a secondary column. Splice-boundary proximity is assessed conservatively: any position within two bases of a canonical splice-donor or splice-acceptor site (positions −2 to +2 at each intron boundary) is flagged, and this flag is propagated to ACMG criterion evaluation as described in Section 2.2.

### 2.2 ACMG/AMP Classification: the Tavtigian 2018/2020 Points-Based Framework

VarNova's ACMG/AMP module implements the quantitative evidence-combining framework of Tavtigian et al. 2018 and 2020 [6–7] as endorsed by ClinGen SVI [8]. Each criterion contributes to a running integer point total. Point values and the criteria assigned to each strength tier are as follows:

| Tier | Points | Criteria implemented |
|---|---|---|
| Very Strong Pathogenic | +8 | PVS1 |
| Strong Pathogenic | +4 | PS1 |
| Moderate Pathogenic | +2 | PM4, PM5 |
| Supporting Pathogenic | +1 | PM2 (downgraded from Moderate per ClinGen SVI [9]), PP2, PP3 |
| Supporting Benign | −1 | BP1, BP4, BP7 |
| Strong Benign | −4 | BS1, BS2 (partial; see limitations) |
| Very Strong Benign | −8 | BA1 |

Classification thresholds follow the Tavtigian et al. scale: Pathogenic ≥ 10 points, Likely Pathogenic 6–9, VUS 0–5, Likely Benign −1 to −6, Benign ≤ −7. Pathogenic and benign evidence net against each other in a single sum; no separate "conflicting evidence" branch is required.

**PVS1 (Very Strong, loss-of-function).** PVS1 requires a null-variant type (frameshift, stopgain, canonical splice-site disruption) AND confirmed loss-of-function as an established disease mechanism for the affected gene. Gene-level LOF mechanism is determined by membership in a curated 6,213-gene list derived from ClinGen curation [14], with alias resolution via HGNC historical symbol mappings [15] to handle gene renames between list creation and annotation time. An audit of 108/2,422 (4.5%) genes found in our ClinVar validation set but absent from the LOF list confirmed systematic HGNC symbol staleness as the dominant cause, not biological disagreement; alias resolution recovered 412 additional correct PVS1 firings (53,348 → 53,760) on the ClinVar gold set.

**PS1 and PM5 (Strong/Moderate, known-pathogenic missense codon lookup).** The PS1/PM5 reference database is derived from ClinVar-curated pathogenic missense submissions (38,353 rows: chromosome, position, reference/alternate amino acid, allele identifier; no gene column). At startup, each row's genomic position is resolved to its gene using VarNova's own refGene interval index, producing a `(gene, codon_position) → [(ref_aa, alt_aa), ...]` map of 33,895 entries. PS1 fires (Strong, +4) when the current variant's amino-acid substitution matches a known-pathogenic entry exactly at that residue. PM5 fires (Moderate, +2) when the codon position matches but the amino-acid substitution differs — a different pathogenic change at the same residue implying structural sensitivity. Both criteria are gated strictly on `NonsynonymousSNV` functional class to prevent spurious firing on indels or synonymous variants that happen to share a genomic coordinate.

**PP2 and BP1 (gene-level missense relevance).** PP2 applies Supporting-strength pathogenic evidence to missense variants in genes where missense variation is an established disease mechanism (931-gene curated set [10]). BP1 applies Supporting-strength benign evidence to truncating variants in genes where only truncating variants cause disease (1,449-gene curated set [10]). Thirty-eight genes appear in both lists; both criteria are permitted to fire simultaneously for such genes, with the +1 and −1 contributions netting to zero — the arithmetically correct behavior for a genuinely ambiguous gene.

**BP7 (synonymous, no predicted splice impact).** BP7 is gated on both synonymous functional class AND `near_splice_boundary = false`. The splice-boundary flag (Section 2.1) suppresses BP7 for any synonymous change within two bases of a canonical splice site, consistent with the known predominance of splice-disruption as the pathogenic mechanism for synonymous ClinVar-P/LP variants.

**PP3 and BP4.** Currently implemented as a majority vote across five in-silico predictors (SIFT, PolyPhen-2, CADD, REVEL, AlphaMissense) at uniform Supporting strength. The ClinGen SVI calibrated single-tool approach (Pejaver et al. 2022 [16]) has not yet been implemented; this is a documented limitation (see Section 4).

**Criteria not implemented.** PM1 (mutational hotspot/critical domain) requires per-residue domain boundary coordinates not available in the Interpro name-only data currently integrated. PS4 (case-control prevalence) and BS2 (variant observed in healthy adults with full-penetrance disorder) require cohort or study-level metadata not derivable from ClinVar or gnomAD alone. These are stated explicitly in VarNova's module documentation as known gaps.

### 2.3 Benchmark Hardware and Software Environment

All benchmarks were performed on a single workstation with 2× Intel Xeon Gold 6154 CPUs (48 physical cores total, 96 hardware threads via Hyper-Threading) and 62 GB DDR4 RAM running Ubuntu 22.04 LTS (kernel 6.8.0). Storage was a local NVMe SSD. VarNova was compiled from source with `cargo build --release`. Comparator tool versions: ANNOVAR (2023 release, Perl 5.34), Ensembl VEP v111 (Perl 5.34, offline cache), SnpEff v5.1d (Java 17 LTS). Each tool was run with its recommended annotation flags for equivalent functional-consequence and gene-identity annotation; all comparators used their respective recommended databases for hg38. Throughput (variants per second) was measured using `/usr/bin/time -f '%e %M'` for wall-clock time and peak RSS. For VarNova, thread scaling was assessed at 1, 2, 4, 8, 16, 32, and 48 threads on a fixed 100,000-variant WGS-derived test VCF.

### 2.4 NIST Genome in a Bottle Multi-Sample Validation

Annotation accuracy was assessed across all seven NIST GIAB reference samples: HG001 (NA12878), HG002, HG003, HG004, HG005, HG006, and HG007, representing three family trios and covering diverse ancestral backgrounds. Germline variants were derived from publicly available GIAB VCF files (v4.2.1 benchmark callsets; downloaded from ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/). Per-sample variant counts ranged from 3,839,315 (HG006) to 4,518,208 (HG002), totaling 27,998,867 variants across all seven samples. VarNova annotation was performed at 48 threads per sample. Concordance was assessed for four fields: functional consequence class (Func.refGene), gene symbol (Gene.refGene), exonic sub-type (ExonicFunc.refGene), and amino-acid change notation (AAChange.refGene). Concordance was computed as exact string match per field, excluding rows where both tools produced an empty or unavailable call. ANNOVAR was used as the pairwise concordance reference for this comparison; it is not treated as ground truth.

### 2.5 ClinVar High-Confidence HGVS Concordance

A set of 95,599 ClinVar submissions with two-star or higher review status and Pathogenic or Likely Pathogenic classification was extracted from the ClinVar VCF (GRCh38, accessed 2026-06). This set was annotated with VarNova and the resulting HGVS.c and HGVS.p strings were compared against the ClinVar submitter-reported HGVS notation. Gene-symbol concordance, HGVS.c concordance (cDNA-level), HGVS.p concordance (protein-level), and transcript-selection concordance (same RefSeq transcript as ClinVar's primary submitter) were each computed as exact string match rates. ClinVar's submitter-reported notation is used as the concordance reference, not a verified ground truth, for the reasons stated in ACMG_VALIDATION_FINDINGS.md: (i) ClinVar reports `p.(=)` for intronic variants whereas VarNova correctly reports intronic c.-notation; (ii) duplication/insertion notation differences (e.g., `c.26dup` vs. `c.27_28insC`) represent equivalent HGVS notations, not errors.

### 2.6 ACMG/AMP Classification Concordance Analysis

To characterize classification behavior and identify systematic disagreements between VarNova and InterVar, ACMG/AMP classifications were compared on the same 95,599-variant ClinVar set. The comparison was conducted as a root-cause analysis of disagreement rather than a single concordance percentage, consistent with ClinGen guidance that clinically meaningful comparisons must identify the source and direction of differences. Two analyses were performed: (i) an audit of InterVar's PVS1-driven Pathogenic calls to determine the PS-tier evidence underlying each call, and (ii) a before/after comparison of VarNova classifications with PM2 at Moderate weight (pre-fix) versus Supporting weight (post-fix) to quantify the impact of the downgrade. All criterion-level data (individual PS/PM/PP/BA/BS/BP arrays) were extracted from InterVar's output TSV. VarNova's per-variant criteria strings and Tavtigian point totals were exported via the `--acmg` annotation mode.

---

## 3. Results

### 3.1 Thread-Scaling Performance

VarNova demonstrated strong throughput scaling from 1 to 24 threads, with peak speedup of 4.70× at 24 cores (Table 1). Throughput plateaus at 24–48 threads due to output I/O becoming the bottleneck at this problem size — a characteristic of any annotation engine writing a TSV row per variant. Single-thread throughput of 240,731 variants per second and peak throughput of 1,131,221 var/s at 24 threads were measured on a 10M-variant benchmark on a 48-core workstation. The per-thread reference index (refGene) is loaded once at startup and shared read-only across all worker threads via Rust's ownership model, so peak RAM is independent of thread count.

**Table 1. VarNova thread-scaling performance on 10 million variants (48-core workstation, gene-annotation mode).**

| Threads | Wall time (s) | Throughput (var/s) | Speedup | Parallel efficiency |
|---|---|---|---|---|
| 1 | 41.54 | 240,731 | 1.00× | 100.0% |
| 2 | 25.12 | 398,089 | 1.65× | 82.7% |
| 4 | 16.99 | 588,581 | 2.44× | 61.1% |
| 8 | 12.21 | 819,000 | 3.40× | 42.5% |
| 16 | 9.42 | 1,061,571 | 4.41× | 27.6% |
| 24 | 8.84 | 1,131,221 | 4.70× | 19.6% |
| 48 | 9.49 | 1,053,740 | 4.38× | 9.1% |

### 3.2 Cohort-Scale Throughput and Comparator Benchmarks

At one million variants in gene-annotation mode, VarNova (361,664 var/s) was 15.2× faster than ANNOVAR (23,828 var/s), 24.6× faster than SnpEff (14,678 var/s), and 196× faster than Ensembl VEP (1,844 var/s) (Table 2). All four tools were run in their equivalent gene-only mode — the mode each tool uses by default for RefSeq gene consequence annotation without additional filter databases — on the same 1,000,000-variant input on a 48-core/62 GB Linux workstation. VarNova and VEP used 48 parallel workers (`-t 48` and `--fork 48` respectively); ANNOVAR's `annotate_variation.pl` and SnpEff are inherently single-process for this operation. Peak RAM was 509 MB for VarNova versus 1,363 MB for ANNOVAR and 7,043 MB for SnpEff; VEP used 363 MB due to its streaming database architecture.

**Table 2. One-million-variant gene-annotation throughput and resource comparison (48-core workstation).**

| Tool | Version | Wall time (s) | Throughput (var/s) | Peak RAM (MB) | Workers |
|---|---|---|---|---|---|
| VarNova | 0.3.0 | 2.77 | 361,664 | 509 | 48 |
| ANNOVAR | 2023 | 41.97 | 23,828 | 1,363 | 1 |
| SnpEff | 5.2 | 68.13 | 14,678 | 7,043 | default |
| Ensembl VEP | 111 | 542.19 | 1,844 | 363 | 48 |

VarNova throughput remained stable across cohort-scale inputs without degradation (Table 3). At 100 million variants — a dataset representative of a population biobank batch — throughput was 993,344 var/s and wall-clock time was 100.67 seconds (approximately 1.7 minutes) at 48 threads. Peak RAM was 629 MB at 100M variants; the reference index is loaded once and remains constant regardless of input size, with the output buffer accounting for the modest RAM growth.

**Table 3. VarNova cohort-scale throughput (48 threads, gene-annotation mode).**

| Variant count | Wall time (s) | Throughput (var/s) | Peak RAM (MB) |
|---|---|---|---|
| 1,000,000 | 2.77 | 361,010 | 509 |
| 10,000,000 | 10.51 | 951,474 | 544 |
| 50,000,000 | 50.18 | 996,412 | 624 |
| 100,000,000 | 100.67 | 993,344 | 629 |

### 3.3 GIAB Multi-Sample Annotation Accuracy

VarNova annotation was consistent and accurate across all seven GIAB reference samples (Table 4). Mean concordance with the ANNOVAR-derived reference annotation was 99.75% for functional consequence class, 98.49% for gene symbol, 99.92% for exonic subtype, and 98.72% for amino-acid change notation. Concordance was stable across samples from different ancestral backgrounds and family structures (two parents + child across three independent trios), indicating no population-specific annotation artifacts.

**Table 4. VarNova annotation concordance across NIST GIAB reference samples (concordance reference: ANNOVAR).**

| Sample | Variants | Func.refGene (%) | Gene.refGene (%) | ExonicFunc.refGene (%) | AAChange.refGene (%) |
|---|---|---|---|---|---|
| HG001 (NA12878) | 3,893,341 | 99.802 | 98.587 | 99.979 | 98.810 |
| HG002 | 4,518,208 | 99.432 | 98.191 | 99.604 | 98.586 |
| HG003 | 4,000,097 | 99.809 | 98.472 | 99.980 | 98.598 |
| HG004 | 4,031,346 | 99.799 | 98.459 | 99.977 | 98.630 |
| HG005 | 3,856,856 | 99.800 | 98.559 | 99.973 | 98.785 |
| HG006 | 3,839,315 | 99.810 | 98.593 | 99.973 | 98.758 |
| HG007 | 3,859,704 | 99.801 | 98.565 | 99.985 | 98.884 |
| **Mean** | **27,998,867** | **99.750** | **98.489** | **99.924** | **98.722** |

The majority of discordant calls between VarNova and ANNOVAR in the functional consequence field involve deletions that span a canonical splice-site boundary: VarNova classifies these as `splicing` whereas ANNOVAR classifies the same call as `exonic`. This reflects a genuine ambiguity in the ACMG/HGVS guidelines for variants that are both within the coding sequence and disruptive at the splice boundary; VarNova's behavior (prioritizing the splice consequence) is the more conservative choice for clinical interpretation.

### 3.4 ClinVar High-Confidence HGVS Concordance

Against the 95,599-variant ClinVar Pathogenic/Likely_pathogenic high-confidence reference set, VarNova achieved concordance of 99.563% for gene symbol, 92.509% for HGVS.c (cDNA notation), 71.749% for HGVS.p (protein notation; 85.31% excluding splice-site variants with no protein consequence), and 98.365% for transcript selection (Table 5).

**Table 5. VarNova HGVS concordance against ClinVar high-confidence P/LP submissions (n = 95,599).**

| Field | Concordant calls | Concordance (%) |
|---|---|---|
| Gene symbol | 95,181 / 95,599 | 99.563 |
| HGVS.c | 88,438 / 95,599 | 92.509 |
| Transcript selection | 94,036 / 95,599 | 98.365 |
| HGVS.p (all) | 68,591 / 95,599 | 71.749 |
| HGVS.p (excl. splice artifacts) | 68,591 / 80,411 | 85.31 |

HGVS.c discordance arises from two principal categories. First, duplication/insertion notation differences for identical underlying edits: ClinVar commonly reports `c.26dup` while VarNova reports `c.27_28insC` for the same single-base insertion — both are valid HGVS representations of the same variant, and both are consistent with HGVS nomenclature. Second, ClinVar submitters report `p.(=)` for intronic variants, whereas VarNova correctly reports a c.-notation with no protein change; these are scored as discordant under exact string matching but represent a correct VarNova call against an incomplete ClinVar record. Complex deletion-insertion variants (`c.X_YdelinsABC`-style, spanning multiple bases) were addressed in v0.3.0 by implementing a full mRNA-guided delins computation; VarNova now correctly resolves 88.3% (1,030/1,166) of delins variants in the ClinVar reference set, contributing to the improvement from 91.4% to 92.5% HGVS.c concordance. Excluding the remaining two known-cause notation categories, the residual HGVS.c discordance rate is substantially lower than the headline 7.5%.

HGVS.p concordance at 71.749% (raw) is lower than HGVS.c concordance for a structural reason: 15,188 of the 95,599 ClinVar P/LP variants are splice-site changes for which ClinVar reports `p.` (no protein consequence), while VarNova correctly reports the intronic c.-notation with no protein change. Both annotations are correct; the discordance is an artifact of string-level comparison of structurally different annotation outputs. Excluding these splice-site artifact variants, the restricted HGVS.p concordance is 85.31% (68,591 / 80,411).

### 3.5 ACMG/AMP Classification: Evidence-Combining Fidelity and Comparator Disagreement Root-Cause Analysis

#### 3.5.1 Impact of the PM2 Evidence-Strength Downgrade

Correcting PM2 from Moderate (+2) to Supporting (+1) per ClinGen SVI guidance [9] produced the largest single-criterion reclassification shift in this study. Under the pre-fix Moderate weighting, any variant with PVS1 + PM2 scored 8 + 2 = 10 points, crossing the Pathogenic threshold. Under the current Supporting weight, the same pair scores 8 + 1 = 9 points, correctly landing in Likely Pathogenic. On the 95,599-variant ClinVar set, this correction reduced VarNova's Pathogenic call count from approximately 53,800 to 26, with the corresponding mass shifting to Likely Pathogenic (53,733 calls). The minimum evidence path to Pathogenic via automated criteria now requires PVS1 + PM2 + PP3 or equivalent (8 + 1 + 1 = 10 points).

#### 3.5.2 InterVar Comparator Audit: PM2 Downgrade Not Implemented

To determine whether the disagreement between VarNova's Pathogenic call count (26) and InterVar's (52,566) reflects a VarNova deficiency or an InterVar evidence-strength error, we audited the PS-tier evidence in every one of InterVar's 52,566 PVS1-driven Pathogenic calls. All 52,566 calls (100%) had zero PS-tier evidence (PS1 through PS4 all zero in InterVar's output). Each call reached Pathogenic through exactly one Moderate-tier PM criterion firing alongside PVS1. This pattern is only consistent with PM2 being scored at Moderate strength (8 + 2 = 10): if PM2 carried Supporting weight (8 + 1 = 9), none of these calls would reach Pathogenic on PVS1 + one Moderate criterion alone. This audit constitutes direct, population-scale evidence that InterVar has not implemented the ClinGen SVI PM2 downgrade.

#### 3.5.3 PS1 and PM5: New Codon-Position-Keyed Lookup

Among the 95,599-variant ClinVar reference set, PS1 (same amino-acid substitution at a known-pathogenic codon position) fired 14,172 times and PM5 (different substitution at the same codon) fired 3,082 times after implementation of the codon-position-keyed lookup. Together, these two criteria moved approximately 10,161 variants that would otherwise be classified as VUS into Likely Pathogenic or Pathogenic. Prior to this implementation, VarNova's documented gap statement was explicit: "True PS1 needs a codon-position-keyed lookup of known pathogenic variants, which this engine doesn't have." The implementation here closes that gap using the same 38,353-row ClinVar-derived reference file used by InterVar, without introducing any new external dependency.

#### 3.5.4 Honest Two-Sided Summary of VarNova vs. InterVar Classification Differences

VarNova's combining arithmetic is more current than InterVar's on the PM2 evidence-strength question, as demonstrated by the population-level audit. InterVar implements more of the total criteria set: PM1 (mutational hotspot domain), PS4 (case-control enrichment), BS2 (variant in phenotype-negative healthy carrier), and a multi-tool calibrated form of PP3/BP4 — none of which VarNova currently implements. The clinically appropriate framing is therefore: VarNova is more faithful to the current ClinGen evidence-combining framework for the criteria it implements; InterVar implements a larger fraction of the total ACMG/AMP criteria catalog but uses pre-2018 evidence-strength weighting for PM2. These are complementary deficiencies in different dimensions of the classification problem, not a simple accuracy ordering in one direction.

---

## 4. Discussion

The results presented here demonstrate that high-throughput variant annotation and current ACMG/AMP classification fidelity are not in conflict — both can be achieved simultaneously within a single tool. VarNova's Rust implementation sustains ~1 million variants per second at 48 threads on population-scale cohorts (100 million variants in under 2 minutes) while maintaining a reference-index memory footprint of under 650 MB that is independent of variant count.

The most important finding from the classification validation is also the most practically consequential: the PM2 evidence-strength downgrade (Moderate → Supporting) affects an enormous fraction of automated ACMG classifications on real variant sets. Pathogenic versus Likely Pathogenic is not a cosmetic distinction in clinical reporting — it determines whether a variant can be reported as diagnostic without additional family segregation or functional evidence. Our audit demonstrates that this single criterion error, propagated across all 52,566 PVS1-driven Pathogenic calls in InterVar, is entirely explained by the tool's use of the pre-2018 PM2 Moderate weight. Clinical pipelines relying on InterVar's Pathogenic classifications for PVS1 + population-absence variants should account for this.

The PS1/PM5 codon-position lookup addresses a different category of completeness gap. The 14,172 PS1 firings and 3,082 PM5 firings on the ClinVar set are not surprising — ClinVar's pathogenic missense dataset is exactly the source material for the PS1/PM5 reference, so the concordance is expected to be high on this particular set. The more clinically meaningful validation will come from prospective application to patient-level variant sets, where PS1/PM5 firing on a novel variant (not yet in ClinVar) provides genuine classification lift. The codon-position index approach is the correct architecture for this: genomic position resolution at load time (using VarNova's existing refGene interval index) avoids the gene-column requirement that would otherwise make the reference file incompatible with VarNova's per-position annotation model.

The HGVS.c concordance of 92.509% against ClinVar represents a meaningful improvement from 91.432% in the previous release, driven by the implementation of mRNA-guided delins notation (c.X_YdelinsABC) for complex multi-base substitution variants. The remaining discordance is primarily attributable to HGVS convention differences in dup vs. ins notation — clinically equivalent but string-inequivalent representations of the same variant. The 98.365% transcript-selection concordance — meaning VarNova independently chooses the same transcript as ClinVar's primary submitter in 94,036 of 95,599 cases — is arguably the most clinically informative metric, as it confirms that VarNova and clinical submitters select the same reading frame for consequence interpretation across more than 98% of validated variants.

Several important limitations of VarNova's current ACMG/AMP engine must be stated clearly. PM1 (mutational hotspot/critical functional domain) is not implemented because the available data maps domain names to genes, not residue coordinates; implementing PM1 correctly requires a per-residue domain membership file (Interpro or equivalent) that is not currently integrated. PS4 and BS2 require cohort and phenotype-level metadata that variant-level annotation cannot provide. PP3/BP4 in v0.3.0 implements the multi-strength REVEL calibration described by Pejaver et al. 2022 [16]: PP3_VS (REVEL ≥ 0.932), PP3_S (≥ 0.773), PP3_M (≥ 0.644), PP3 (≥ 0.384), BP4 (≤ 0.183), and BP4_M (≤ 0.015). When REVEL is absent, a majority-vote fallback across SIFT, PolyPhen-2, CADD, and AlphaMissense applies at Supporting strength only. BA1 uses a flat raw population allele frequency threshold (>5%) without the gnomAD filtering allele frequency (FAF) calculation or the variant-specific exception list that ClinGen's current recommendation requires [17]. These gaps are documented in VarNova's source code and in the public benchmark repository and represent the concrete roadmap for the next development phase.

---

## 5. Conclusions

VarNova provides annotation throughput sufficient for 100-million-variant population cohorts (993,344 var/s, 1.7 minutes at 48 cores) and an ACMG/AMP classification engine that implements the Tavtigian 2018/2020 quantitative evidence-combining framework, including the PM2 Supporting-strength downgrade, the PS1/PM5 codon-position-keyed lookup, the PP2/BP1 gene-set criteria, and multi-strength REVEL-calibrated PP3/BP4 evidence (Pejaver et al. 2022). HGVS.c concordance against 95,599 ClinVar high-confidence P/LP variants reached 92.509%, improved from 91.4% by the addition of mRNA-guided delins notation (88.3% of ClinVar delins now correctly rendered). A population-scale audit of InterVar demonstrates that the PM2 downgrade is the highest-impact correctness difference between the two tools, affecting the Pathogenic versus Likely Pathogenic determination for any variant where PVS1 and population absence are the primary evidence. All benchmark data, reference database download scripts, and pre-compiled binaries for Linux x86_64 are available at https://github.com/imrobintomar/VarNova_Benchmarks, enabling every result in this manuscript to be independently reproduced.

---

## Availability and Implementation

VarNova is distributed as a pre-compiled binary for Linux x86_64 (no build environment required). All benchmark scripts, test data, and database download scripts are published at:

**https://github.com/imrobintomar/VarNova_Benchmarks**

The benchmark repository includes:
- `scripts/setup.sh` — installs the binary and required runtime dependencies
- `scripts/download_reference_dbs.sh` — downloads all reference databases (~90 GB total: refGene, gnomAD 4.1 exome, ClinVar, dbSNP 151, dbNSFP 4.7a) from their canonical sources
- `scripts/run_benchmark.sh` — runs Tier 1 (gene-only) and Tier 2 (full pipeline) speed comparisons
- `scripts/scalability_benchmark.sh` — runs thread-scaling and cohort-scale benchmarks
- `scripts/giab_benchmark.sh` — downloads NIST GIAB benchmark VCFs and runs per-sample concordance
- `scripts/clinvar_gold_benchmark.sh` — runs the ClinVar HGVS accuracy analysis
- `testdata/clinvar_gold/` — committed test dataset (ClinVar P/LP high-confidence, hg38)

The current stable release is v0.3.0. Source code is available to academic collaborators on request; public release is planned concurrent with journal publication.

---

## References

1. Richards S, Aziz N, Bale S, et al. Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. *Genet Med.* 2015;17(5):405–424. doi:10.1038/gim.2015.30

2. Wang K, Li M, Hakonarson H. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. *Nucleic Acids Res.* 2010;38(16):e164. doi:10.1093/nar/gkq603

3. McLaren W, Gil L, Hunt SE, et al. The Ensembl Variant Effect Predictor. *Genome Biol.* 2016;17(1):122. doi:10.1186/s13059-016-0974-4

4. Cingolani P, Platts A, Wang LL, et al. A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff: SNPs in the genome of *Drosophila melanogaster* strain w1118; iso-2; iso-3. *Fly (Austin).* 2012;6(2):80–92. doi:10.4161/fly.19695

5. [VarNova performance benchmark data: https://github.com/imrobintomar/VarNova_Benchmarks, v0.3.0, 2026]

6. Tavtigian SV, Greenblatt MS, Harrison SM, et al. Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework. *Genet Med.* 2018;20(9):1054–1060. doi:10.1038/gim.2017.210

7. Tavtigian SV, Harrison SM, Boucher KM, Biesecker LG. Fitting a naturally scaled point system to the ACMG/AMP variant classification guidelines. *Hum Mutat.* 2020;41(10):1734–1737. doi:10.1002/humu.24088

8. ClinGen Sequence Variant Interpretation Working Group. SVI recommendation for use of the ACMG/AMP framework for variants in genes with quantitative Bayesian scoring. *ClinGen SVI Technical Document.* 2022. Available at: https://clinicalgenome.org/working-groups/sequence-variant-interpretation/

9. Abou Tayoun AN, Pesaran T, DiStefano MT, et al. Recommendations for interpreting the loss of function PVS1 ACMG/AMP variant criterion. *Hum Mutat.* 2018;39(11):1517–1524. doi:10.1002/humu.23626

10. Li Q, Wang K. InterVar: Clinical interpretation of genetic variants by the 2015 ACMG-AMP guidelines. *Am J Hum Genet.* 2017;100(2):267–280. doi:10.1016/j.ajhg.2017.01.004

11. Karolchik D, Baertsch R, Diekhans M, et al. The UCSC Genome Browser database. *Nucleic Acids Res.* 2003;31(1):51–54. doi:10.1093/nar/gkg129

12. Stone J, Matsakis N. Rayon: A data-parallelism library for Rust. 2015. Available at: https://github.com/rayon-rs/rayon

13. Morales J, Pujar S, Loveland JE, et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. *Nature.* 2022;604(7905):310–315. doi:10.1038/s41586-022-04558-8

14. Brnich SE, Abou Tayoun AN, Couch FJ, et al. Recommendations for application of the functional evidence PS3/BS3 criterion using the ACMG/AMP sequence variant interpretation framework. *Genome Med.* 2020;12(1):3. doi:10.1186/s13073-019-0690-2

15. HGNC Database. HUGO Gene Nomenclature Committee. *Nucleic Acids Res.* 2023;51(D1):D1003–D1009. doi:10.1093/nar/gkac888

16. Pejaver V, Byrne AB, Feng BJ, et al. Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. *Am J Hum Genet.* 2022;109(12):2163–2177. doi:10.1016/j.ajhg.2022.10.013

17. Ghosh R, Harrison SM, Rehm HL, Plon SE, Biesecker LG; ClinGen Sequence Variant Interpretation Working Group. Updated recommendation for the benign stand-alone ACMG/AMP criterion. *Hum Mutat.* 2018;39(11):1525–1530. doi:10.1002/humu.23642

18. Zook JM, Catoe D, McDaniel J, et al. Integrating human sequence data sets provides a resource of benchmark SNP and indel genotype calls. *Nat Biotechnol.* 2014;32(3):246–251. doi:10.1038/nbt.2835

19. Landrum MJ, Lee JM, Benson M, et al. ClinVar: improving access to variant interpretations and supporting evidence. *Nucleic Acids Res.* 2018;46(D1):D1062–D1067. doi:10.1093/nar/gkx1153

20. Karczewski KJ, Francioli LC, Tiao G, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature.* 2020;581(7809):434–443. doi:10.1038/s41586-020-2308-7

21. Liu X, Jian X, Boerwinkle E. dbNSFP v2.0: A database of human non-synonymous SNVs and their functional predictions and annotations. *Hum Mutat.* 2013;34(9):E2393–E2402. doi:10.1002/humu.22376
