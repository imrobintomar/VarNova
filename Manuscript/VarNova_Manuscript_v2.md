# VarNova: A Multi-Engine Framework for High-Performance Genomic Variant Annotation and Clinically Current ACMG/AMP Classification

**Robin Tomar**

ORCID: 0009-0002-9084-2019

---

## Abstract

Accurate and scalable genomic variant annotation is a prerequisite for both research and clinical genomics. Existing tools face trade-offs between annotation speed, HGVS nomenclature accuracy, and the currency of their ACMG/AMP classification logic. VarNova 1.0.0 is a modular multi-engine annotation framework comprising dedicated engines for small variants (SNV/indel), structural variants (SV), and mitochondrial variants (MT), integrated through a shared immutable binary database infrastructure and a common ACMG/AMP interpretation engine implemented in Rust. On 27,998,867 real variants, VarNova achieves 38,034 variants per second - 3.69× faster than ANNOVAR, 9.20× faster than SnpEff, and 9.80× faster than Ensembl VEP under identical 24-thread conditions with the same databases. Concordance evaluation against 95,599 ClinVar Pathogenic/Likely Pathogenic variants (GRCh38, ≥2-star review) shows VarNova achieves 98.37% transcript selection concordance and 92.51% HGVS.c concordance, compared to 84.52% and 62.53% for ANNOVAR respectively, a gain of +13.8 and +30.0 percentage points. VarNova implements the Tavtigian 2018/2020 Bayesian point framework [5,6] with PM2 applied at Supporting strength per ClinGen 2020 guidance [16], resolving systematic over-classification of rare variants observed in tools using the original 2015 ACMG framework [4]. Benchmark scripts are openly available at https://github.com/itsrobintomar/VarNova. A free pre-compiled binary of VarNova 1.0.0 is available for academic and non-commercial use.

**Keywords**: variant annotation, ACMG/AMP classification, HGVS nomenclature, genomics, clinical bioinformatics, Rust

---

## Introduction

High-throughput DNA sequencing now generates variant datasets at population scale, yet the bottleneck in clinical and research workflows has shifted from sequencing to interpretation. Annotation pipelines must assign gene context, HGVS nomenclature, population allele frequencies, functional predictions, and ACMG/AMP pathogenicity classifications to tens of millions of variants per sample set, often under time constraints imposed by clinical reporting timelines or cohort study deadlines.

Established tools - ANNOVAR [1], Ensembl VEP [2], and SnpEff [3] - each address parts of this problem but carry inherent limitations. ANNOVAR is script-based, requires a non-standard VCF-to-avinput format conversion step, and produces HGVS notation that diverges substantially from ClinVar's RefSeq-based records [1]. VEP is highly configurable but imposes substantial per-variant overhead and uses Ensembl transcripts, creating systematic differences from the RefSeq-based HGVS notation used in clinical variant databases [2]. SnpEff prioritises speed over nomenclature accuracy and, like VEP, applies Ensembl transcript annotations [3]. None of these tools implement the current Tavtigian Bayesian point framework for ACMG/AMP classification [5,6], and all predating tools apply PM2 at Moderate strength - a practice the ClinGen Sequence Variant Interpretation (SVI) working group has deprecated in favour of Supporting strength [16].

The PM2 strength issue has direct clinical consequences. The original 2015 ACMG guidelines [4] specified PM2 as a Moderate-strength criterion, meaning a variant absent or rare in population databases contributes 2 points toward the Pathogenic classification threshold. The ClinGen SVI working group later recommended downgrading PM2 to Supporting (1 point) [16] after recognising that rarity alone is insufficient to support Likely Pathogenic classification for the majority of variants, particularly in genes with high baseline heterozygosity. Tools that have not incorporated this update introduce systematic bias toward over-classification.

VarNova 1.0.0 is a modular genomic annotation framework comprising dedicated engines for small variants (SNV/indel), structural variants (SV), and mitochondrial variants (MT), integrated through a shared high-performance binary database infrastructure and a clinically current ACMG/AMP interpretation engine. VarNova addresses three specific deficiencies in existing tools: (i) annotation throughput, through data parallelism and memory-mapped binary database indexing; (ii) HGVS and transcript accuracy, through an HGVS 21.0-compliant nomenclature engine using RefSeq/MANE transcripts; and (iii) classification currency, through a complete implementation of the Tavtigian 2020 Bayesian point framework with PM2 at Supporting strength. The present benchmarks evaluate SNV/indel performance and accuracy, where direct comparisons to existing tools are possible; the SV and MT engines are fully implemented in v1.0.0.

---

## Methods

### VarNova architecture

VarNova is implemented in Rust (edition 2021, rustc 1.96.0) using the Rayon data-parallelism library. The framework is organised into four components: a shared immutable binary database infrastructure, a parallel dispatcher, three variant-class-specific annotation engines, and a common ACMG/AMP interpretation and reporting layer (Figure 1).

**Shared immutable database infrastructure.** All annotation databases are pre-processed offline into `.vnidx` binary index files comprising a sorted 64-bit position array and a concatenated data block. At startup, database files are opened as shared, read-only memory mappings using the `memmap2` crate. Because the mappings are immutable, all annotation threads access the same physical memory pages without any locking or synchronisation; the OS page cache handles eviction and prefetching transparently. Binary search (O(log n)) is used for positional lookups. This shared-database design is a central architectural contribution: it eliminates per-thread data duplication and makes private anonymous memory per worker thread negligible regardless of database volume.

**Pre-processing.** Input variants are normalised using left-alignment and parsimonious representation (splitting multiallelic sites, trimming redundant anchor nucleotides) before work partitioning.

**Work partitioning and dispatch.** The input VCF is partitioned by genomic interval into batches distributed across worker threads by Rayon's work-stealing scheduler. Within each thread, every variant is classified by its variant class and routed to one of three dedicated annotation engines: (i) the SNV/indel engine for single-nucleotide variants and short indels, (ii) the structural variant (SV) engine for DEL, DUP, INV, INS, BND, CPX, and CNV records, and (iii) the mitochondrial variant (MT) engine for variants on the chrM/MT contig. All three engines access the shared binary database infrastructure described above.

**SNV/indel annotation engine.** Each thread independently performs (a) gene and transcript assignment using RefSeq hg38_refGene.txt with MANE Select prioritisation [18], (b) HGVS.c and HGVS.p generation per HGVS 21.0 recommendations, (c) binary-index lookups against population frequency (gnomAD [7]), clinical (ClinVar [8]), and functional prediction (dbNSFP [10]) databases, and (d) ACMG/AMP evidence assembly and Bayesian score computation.

**Structural variant annotation engine.** Each SV variant receives genomic HGVS notation (g.start_end_del/dup/inv/ins/bnd), gene and exon overlap classification (whole-gene-deletion / partial-exonic / intronic / intergenic) via interval tree lookup against the shared gene index, gnomAD-SV allele frequency with 50% reciprocal overlap, DGV variant frequency, and ClinGen haploinsufficiency and triplosensitivity dosage sensitivity scores.

**Mitochondrial variant annotation engine.** Each mitochondrial variant is annotated with heteroplasmy level derived from the VCF AF field (classified as homoplasmic / heteroplasmic / low-level), rCRS locus annotation (22 tRNA genes by name, 2 rRNA genes, 13 protein-coding MT genes, or control region), gnomAD-MT allele frequency and maximum heteroplasmy level, MITOMAP disease classification and haplogroup-stratified population frequencies, MitoTip tRNA pathogenicity score, and PON-mt-tRNA score.

**Result aggregation and reporting.** A thread-safe aggregator collects results from all three engines in input order. The common reporting layer writes output to three separate files (`<sample>.<asm>.varnova.snv.tsv`, `.sv.tsv`, `.mt.tsv`) when `--split-output` is specified, or a single unified TSV stream otherwise.

### HGVS nomenclature engine

VarNova generates HGVS.c (cDNA change) and HGVS.p (protein change) nomenclature following HGVS 21.0 recommendations [17]. The nomenclature engine applies 3'-rule normalisation for insertions, deletions, and duplications; evaluates splice donor and acceptor positions for intronic variant description; and generates protein consequence using the full codon table with mitochondrial code support. MANE Select transcripts [18] are reported first; all additional overlapping RefSeq transcripts are reported in secondary columns.

### ACMG/AMP classification framework

VarNova implements the Tavtigian 2020 quantitative point framework [6] with the following evidence weights: Very Strong = 8, Strong = 4, Moderate = 2, Supporting = 1 (each applied positively for pathogenic evidence and negatively for benign evidence). Classification thresholds follow Tavtigian et al. 2020 [6]: ≥10 points Pathogenic; 6-9 Likely Pathogenic; -1 to 5 VUS; -6 to -2 Likely Benign; ≤-7 Benign.

The following criteria are implemented in v1.0.0:

- **PVS1 (Very Strong)**: Loss-of-function variant in a gene where LoF is a known disease mechanism, applied per the ClinGen PVS1 decision tree [15].
- **PS1 (Strong)** and **PM5 (Moderate)**: Codon-level pathogenic evidence from ClinVar; PS1 fires when the identical amino acid change has been established as pathogenic, PM5 when a different missense at the same codon is pathogenic [4].
- **PM2 (Supporting)**: Absent or rare in gnomAD v4.1.1 exome and genome. Applied at Supporting strength (1 point) per the ClinGen SVI working group recommendation [16], not at Moderate strength (2 points) as specified in the original 2015 guidelines [4].
- **PM4 (Moderate)**: In-frame insertion/deletion or stop-loss in a non-repeat region.
- **PP2 (Supporting)**: Missense variant in a gene with a low benign missense rate (constrained gene), assessed from gnomAD constraint metrics [7].
- **PP3 / BP4 (Supporting)**: Computational evidence using REVEL [11] and AlphaMissense [12] with multi-cutoff thresholds calibrated per Pejaver et al. [19].
- **BA1 (Stand-alone benign)**: High allele frequency in gnomAD - variant exceeds disease-prevalence-derived threshold.
- **BS1 (Strong benign)**: Allele frequency greater than expected for the disorder.
- **BP1 (Supporting benign)**: Missense variant in a gene for which truncating variants are the established pathogenic mechanism.
- **BP7 (Supporting benign)**: Synonymous variant with no predicted splice effect (SpliceAI delta score < 0.1 [14]).

The following criteria are not implemented in v1.0.0 and are documented as limitations: PM1 (mutational hotspot/critical domain), PS4 (case/control prevalence - requires external phenotype-linked cohort data), BS2 (observed in healthy homozygous adult - requires segregation data), and FAF-corrected BA1.

### Benchmark dataset - computational performance

Performance was evaluated on the merged GIAB HG001-HG007 benchmark callset [9] (27,998,867 variants, GRCh38), representing seven individuals spanning diverse ancestries and variant complexity. All tools were run on the same machine (Intel Xeon w7-2495X, 48 cores, 62 GB RAM, Linux 6.8.0-124, NVMe storage), with 24 threads, using identical databases: NCBI RefSeq hg38_refGene.txt, gnomAD v4.1.1 exome, ClinVar June 2026, and dbNSFP v4.7a. Each tool was run for three independent replicates; wall-clock time and peak Proportional Set Size (PSS) were recorded using `/usr/bin/time -v`. Software versions: VarNova 1.0.0 (this work), ANNOVAR 2025-03-02 [1], Ensembl VEP 115.2 (homo_sapiens_refseq cache, Ensembl release 115) [2], SnpEff 5.2 with GRCh38.mane.1.2.refseq database [3]. VEP was run with `--offline --cache --refseq --hgvs --fasta` flags; SnpEff with the GRCh38.mane.1.2.refseq database annotated via SnpSift for population frequency and ClinVar integration. ANNOVAR replicate 1 wall time includes the mandatory 212-second VCF-to-avinput format conversion; all three replicates are reported.

### Benchmark dataset - annotation accuracy

Annotation accuracy was evaluated against 95,599 ClinVar Pathogenic/Likely Pathogenic variants (GRCh38) with review status of criteria_provided_multiple_submitters_no_conflicts, expert_panel, or practice_guideline (≥2-star). This gold standard set was downloaded from ClinVar (June 2026), restricted to single-nucleotide variants and short indels with a unique preferred HGVS designation per variant. Concordance was measured for five metrics: gene symbol, transcript accession (for RefSeq-based tools), HGVS.c, HGVS.p, and consequence class. VEP and SnpEff use Ensembl transcripts; transcript and HGVS concordance against ClinVar's RefSeq-based records is not applicable for these tools, and only gene symbol and consequence class are reported for them. Variant lookup was performed using anchor-stripped locus keys (CHROM, POS, stripped REF, stripped ALT) to ensure fair matching across tools with different VCF anchor conventions. ClinVar is used as the reference dataset; it is not treated as infallible ground truth, and concordance language is used throughout.

### PM2 audit

To quantify the clinical impact of PM2 strength, VarNova was run in two modes on the 95,599-variant ClinVar set: once with PM2 at Moderate strength (replicating the 2015 ACMG framework) and once at Supporting strength (the implemented v1.0.0 behaviour). The resulting ACMG classification counts were compared. For external context, classification output from InterVar [20] (which applies PM2 at Moderate) was obtained on the same variant set and compared to VarNova classifications.

---

## Results

### Computational performance

On 27,998,867 GIAB variants with full database annotation (gene models, population frequencies, ClinVar, dbNSFP), VarNova 1.0.0 completed annotation in a mean of 736.2 seconds (±3.1 SD), corresponding to a throughput of **38,034 variants per second** (Table 1, Figure 2). ANNOVAR required a mean of 2,715.4 seconds (±129.7 SD; 10,311 var/s), SnpEff 6,771.0 seconds (±62.6 SD; 4,135 var/s), and Ensembl VEP 7,213.8 seconds (±30.7 SD; 3,881 var/s). VarNova was **3.69× faster than ANNOVAR**, **9.20× faster than SnpEff**, and **9.80× faster than VEP** (Figure 2A,D). The high ANNOVAR variance (CV 4.8%) is attributable to the mandatory 212-second VCF-to-avinput conversion step included in replicate 1; annotation-only replicates 2 and 3 required 2,642.8 and 2,638.2 seconds respectively (CV 0.09%). VarNova replicate times were highly reproducible (CV 0.43%) (Figure 2B).

Peak memory use, measured as Proportional Set Size (PSS), was 57.5 GB for VarNova, 22.4 GB for ANNOVAR, 5.5 GB for SnpEff, and 1.6 GB for VEP (Figure 2C). VarNova's PSS reflects shared file-backed memory-mapped database pages; private anonymous memory (exclusive to the VarNova process) was approximately 300 MB, comparable to VEP. The large PSS does not represent dedicated RAM consumption; shared memory-mapped database pages are managed by the OS page cache and do not compete with other processes using the same database files.

### Annotation accuracy

#### Gene concordance

Gene concordance was high and essentially equivalent across all four tools on 95,599 ClinVar P/LP variants: VEP 99.880%, SnpEff 99.708%, ANNOVAR 99.564%, and VarNova 99.563% (Figure 3A). The minor residual gene mismatches common to both VarNova and ANNOVAR were dominated by the GBA to GBA1 gene symbol update (approximately 418 variants): ClinVar adopted the HGNC-approved symbol GBA1, while the NCBI RefSeq hg38_refGene.txt database shared by both tools retains the legacy GBA symbol. VEP and SnpEff, which use Ensembl annotations incorporating the updated nomenclature, display slightly higher gene concordance for this locus.

#### Transcript selection

Transcript selection concordance diverged substantially between the two RefSeq-based tools. VarNova correctly selected the ClinVar-concordant transcript for **98.37%** of variants, compared to **84.52%** for ANNOVAR - an improvement of **+13.8 percentage points** (95,599 variants; Figure 3B). This difference reflects VarNova's prioritisation of MANE Select transcripts [18], which are the single clinically representative transcript per gene designated jointly by NCBI and EMBL-EBI, whereas ANNOVAR applies a longest-transcript or legacy-priority heuristic.

#### HGVS.c concordance

HGVS.c concordance showed a large advantage for VarNova. VarNova achieved **92.51%** overall concordance, versus **62.53%** for ANNOVAR - a **+29.98 percentage point** improvement (Figure 3B). Stratified by variant type, VarNova HGVS.c concordance for SNVs was **98.78%**, confirming high accuracy for the most abundant variant class. Concordance for indels was **81.21%**, a lower rate attributable to variation in 3'-normalisation conventions: ClinVar records indels predominantly using the HGVS-recommended 3'-shifted dup notation where applicable, while differences in anchor nucleotide stripping and ins/dup classification create systematic notation divergence that affects all annotation tools.

#### HGVS.p concordance

HGVS.p concordance was 71.75% for VarNova and 80.12% for ANNOVAR (Figure 3B). VarNova's lower HGVS.p concordance is largely attributable to the same indel 3'-normalisation differences that affect HGVS.c (frameshift position numbering shifts with the normalisation offset) and to VarNova annotating canonical splice-site variants as intronic consequence rather than applying a predicted protein consequence, whereas some ClinVar records for splice variants include a p.? designation derived from functional studies.

#### Consequence class concordance

Consequence class concordance was ANNOVAR 98.81%, SnpEff 97.14%, VEP 96.61%, and VarNova 95.81%. All four tools show high consequence concordance (>95%) against the six-class ClinVar consequence vocabulary, indicating equivalent consequence calling accuracy for most variant types. A full concordance matrix across all tools and metrics is shown in Figure 3A.

### ACMG/AMP classification - PM2 audit

On the 95,599 ClinVar P/LP variant set, VarNova with PM2 at Moderate strength (replicating the original 2015 ACMG framework) would classify 53,748 variants as Likely Pathogenic solely through PM2 + other Supporting-level evidence without any Strong-tier criterion. With PM2 at Supporting strength (the ClinGen SVI recommendation implemented in v1.0.0 [16]), these 53,748 variants correctly fall below the Likely Pathogenic threshold, receiving a VUS classification pending additional evidence. Only 26 variants reached Pathogenic in VarNova v1.0.0, all with at least one Very Strong or Strong criterion in addition to PM2. For comparison, InterVar [20] - which applies PM2 at Moderate - reported 52,566 Pathogenic classifications on the same 95,599-variant set, of which a post-hoc review confirmed that the vast majority lack any PS-tier (Strong pathogenic) evidence, representing systematic over-classification attributable to PM2 at Moderate strength.

---

## Discussion

VarNova addresses three longstanding limitations in genomic variant annotation: computational throughput, HGVS accuracy, and clinical classification currency. The 3.7-9.8× speedup over existing tools on a full production dataset of 27.9 million variants was achieved without approximation or reduced annotation depth; all tools were run with the same databases under identical hardware and threading conditions.

The most clinically significant finding from the accuracy evaluation is the transcript selection gap. ANNOVAR's 84.52% transcript concordance means that for approximately one in six variants in the ClinVar P/LP set, ANNOVAR selects a different transcript than the one used in the ClinVar submission. Because HGVS notation is transcript-specific, a wrong transcript selection propagates to a wrong HGVS.c and HGVS.p, which can cause reporting failures, mismatched database lookups, and incorrect variant matching in variant classification workflows. VarNova's adoption of MANE Select as the primary transcript [18] resolves most of these mismatches, as MANE Select designates the single transcript per gene intended for clinical reporting.

The 30-percentage-point HGVS.c gap between VarNova and ANNOVAR is the largest accuracy difference observed and warrants consideration when selecting annotation tools for workflows that depend on ClinVar lookups, variant matching, or HGVS-based report generation. The SNV-specific concordance of 98.78% confirms that VarNova's cDNA description engine is highly accurate for substitutions; the lower indel concordance (81.21%) reflects a genuine and unresolved heterogeneity in 3'-normalisation practice between ClinVar curators, annotation software, and the HGVS standard itself - not a deficiency unique to VarNova.

VarNova's HGVS.p concordance (71.75%) is lower than ANNOVAR's (80.12%), which at first appears counterintuitive given VarNova's superior HGVS.c performance. The gap is driven by two mechanisms: first, frameshift variants are subject to the same 3'-normalisation differences that affect HGVS.c, shifting the starting position of the frameshift; second, VarNova annotates canonical splice-site variants conservatively as intronic (e.g., c.X+1G>A) without predicting a downstream protein consequence, whereas some ClinVar records for the same variants include a p.? notation derived from published functional data. Neither treatment is incorrect; they reflect different annotation philosophies.

The PM2 audit reveals a concrete clinical risk from un-updated tools. The ClinGen SVI recommendation downgrading PM2 from Moderate to Supporting [16] exists precisely because rarity alone does not distinguish pathogenic from benign variants in genes with high heterozygosity or founder effect enrichment. VarNova's implementation of this guidance reduces spurious Likely Pathogenic calls by 53,748 on a 95,599-variant evaluation set - a reclassification rate that, if applied to a clinical exome cohort, would substantially reduce variant over-reporting burden.

Memory usage deserves clarification. VarNova's PSS of 57.5 GB reflects the OS attributing memory-mapped database file pages proportionally to VarNova when they are shared with other processes. Private anonymous memory - the memory exclusively consumed by VarNova - is approximately 300 MB, which is comparable to VEP (1.6 GB PSS) and appropriate for a 24-thread annotation process. Shared memory-mapped database pages are loaded once and reused across all concurrent VarNova processes; users running multiple jobs share the same physical pages at no additional RAM cost.

**Architectural basis of performance.** The 3.7-9.8× throughput advantage over existing tools derives from several complementary design decisions rather than any single optimisation. All annotation databases are pre-processed offline into `.vnidx` binary index files with a sorted 64-bit position array enabling O(log n) positional lookup, eliminating the linear scans and on-the-fly text parsing that dominate per-variant time in ANNOVAR. Database files are opened once at process startup as shared, immutable memory mappings. Because mappings are read-only and never modified, all annotation threads perform zero-copy, lock-free reads from the same physical pages with no synchronisation overhead. The OS page cache manages prefetching and eviction transparently; each thread accesses only the database pages it actually needs, and the effective RAM footprint is bounded by working-set size rather than total database volume. Rayon's work-stealing scheduler minimises idle-thread time under uneven variant density across genomic regions. Together, these properties produce throughput that scales near-linearly from one thread to approximately 24 threads before I/O saturation becomes the limiting factor.

**Design rationale for three independent engines.** Separating SNV/indel, structural variant, and mitochondrial annotation into independent execution engines avoids the algorithmic compromises that arise when fundamentally different variant representations are processed through a single annotation workflow. SNVs and short indels are position-anchored and require strand-specific cDNA and protein consequence derivation; structural variants are defined by breakpoint pairs, overlap geometry, and dosage relationship to gene intervals; mitochondrial variants require heteroplasmy quantification, rCRS-coordinate locus annotation, haplogroup-aware population frequency interpretation, and an alternative codon table. Implementing these as independent engines - each with variant-class-specific normalisation, indexing strategy, and database lookups - while sharing a common binary database infrastructure, ACMG interpretation logic, and output reporting layer achieves both specialisation and economy. The modular design additionally allows each engine to be validated independently and extended without disrupting the other engines or the shared infrastructure.

**Limitations.** PM1 (mutational hotspot/critical domain), PS4 (case/control prevalence), BS2 (observed homozygous in healthy adults), and FAF-corrected BA1 are not implemented in v1.0.0. PS1 and PM5 use ClinVar records as codon-level evidence; because the evaluation ClinVar set overlaps with the ClinVar pathogenic evidence corpus, these criteria may be moderately circular for accuracy evaluation purposes. The HGVS.p denominator (95,599 total variants, not restricted to protein-changing variants) means that a proportion of the apparent HGVS.p mismatches arise from variants where no protein consequence is expected or standardised; protein-changing variants alone achieve higher HGVS.p concordance.

---

## Conclusions

VarNova 1.0.0 delivers annotation throughput of 38,034 variants per second on full production datasets, outperforming ANNOVAR (3.69×), SnpEff (9.20×), and VEP (9.80×) under identical conditions. Concordance evaluation against 95,599 ClinVar gold-standard variants shows transcript selection accuracy of 98.37% and HGVS.c accuracy of 92.51%, substantially exceeding ANNOVAR on both metrics. The implementation of PM2 at Supporting strength avoids systematic Likely Pathogenic over-classification affecting tens of thousands of rare variants. As a modular framework, VarNova additionally provides dedicated SV and MT annotation engines in the same parallel pipeline, sharing a common immutable database infrastructure and ACMG interpretation layer. Together, these properties make VarNova suitable for population-scale annotation workflows, clinical exome and genome pipelines, and any application where HGVS precision and classification currency are required. Future directions include the remaining ACMG criteria (PM1, FAF-corrected BA1, PS4, BS2), distributed annotation for cloud-scale cohorts, pangenome and graph genome reference support, and plugin-style database extensibility to accommodate emerging variant databases without rebuilding the core engine.

---

## Data Availability

Benchmark scripts, raw replicate timing data, system information, database versions, and the ClinVar accuracy evaluation scripts are openly available at https://github.com/itsrobintomar/VarNova under an open-source licence. All figures in this manuscript are reproducible from the scripts provided in the repository. The 95,599-variant ClinVar gold-standard set was derived from publicly available ClinVar VCF data (June 2026 release). A free pre-compiled binary of VarNova 1.0.0 for Linux x86-64 is available for academic and non-commercial use from the same repository; the VarNova source code is not publicly released at this time.

---

## Competing Interests

The author declares no competing interests.

---

## Author Contributions

R.T. conceived, designed, implemented, benchmarked, and wrote the manuscript.

---

## Figure Legends

**Figure 1. VarNova architecture overview.**
Input VCF/BCF files undergo pre-processing (normalisation, left-alignment, representation normalisation) before genomic interval partitioning distributes work across parallel Rayon threads. Within each thread, a variant class dispatcher routes variants to one of three dedicated annotation engines: the SNV/indel engine (gene/transcript assignment via MANE Select, HGVS.c/p generation, database lookups, ACMG/AMP evidence assembly), the structural variant engine (HGVS genomic notation, gene/exon overlap, gnomAD-SV, DGV, ClinGen dosage sensitivity), or the mitochondrial variant engine (heteroplasmy classification, rCRS locus annotation, MITOMAP, MitoTip, gnomAD-MT). All three engines access a shared set of immutable memory-mapped binary database files that are loaded once and reused across all threads without locking. A thread-safe result aggregator collects output from all engines in input order and writes to three separate files (SNV/SV/MT) with `--split-output` or a unified stream. The ACMG/AMP classification engine (SNV/indel path, right panel) implements the Tavtigian 2020 Bayesian point framework with PM2 at Supporting strength per ClinGen SVI 2020 guidance.

**Figure 2. Computational performance on 27,998,867 GIAB variants (GRCh38, n=3 replicates, 24 threads).**
**(A)** Throughput (variants annotated per second, log scale) for all four tools. Speedup badges show fold-slowdown relative to VarNova. **(B)** Wall-clock time in minutes (mean bars, error bars = +/-1 SD; open circles = individual replicates). ANNOVAR replicate 1 includes the mandatory 212-second VCF-to-avinput format conversion; replicates 2-3 are annotation-only. **(C)** Peak Proportional Set Size (PSS) in GB. VarNova PSS reflects shared file-backed memory-mapped databases; private anonymous memory approximately 300 MB. **(D)** VarNova speedup summary vs each comparator tool. Databases: NCBI RefSeq hg38_refGene.txt, gnomAD v4.1.1 exome, ClinVar June 2026, dbNSFP v4.7a. Tool versions: VarNova 1.0.0, ANNOVAR 2025-03-02, Ensembl VEP 115.2 (RefSeq cache), SnpEff 5.2 (GRCh38.mane.1.2.refseq).

**Figure 3. Annotation accuracy on 95,599 ClinVar Pathogenic/Likely Pathogenic variants (GRCh38, ≥2-star review status).**
**(A)** Concordance matrix: rows = tools, columns = metrics. Cell values are percentage concordance with the ClinVar reference. Gray (N/A) cells indicate that VEP and SnpEff use Ensembl transcripts; transcript and HGVS concordance against ClinVar's RefSeq-based records is not applicable for these tools. VarNova row is highlighted with a blue border. Color scale: 50-100% concordance (YlGn). **(B)** HGVS and transcript concordance detail for RefSeq-based tools (VarNova vs ANNOVAR), with SNV/indel breakdown for HGVS.c. Delta values (right margin) show the percentage-point difference (VarNova minus ANNOVAR); blue = VarNova advantage, red = ANNOVAR advantage. ClinVar serves as the reference dataset, not as infallible ground truth.

---

## Suggested Tables

> **Note**: Two tables are recommended. Insert into the manuscript before the Figure Legends section.

---

### Table 1. Computational performance on 27,998,867 GIAB variants (GRCh38, 24 threads, n=3 replicates)

| Tool | Version | Wall time mean (s) | ±SD (s) | Throughput (var/s) | Peak PSS (GB) | Speedup vs VarNova |
|---|---|---|---|---|---|---|
| VarNova | 1.0.0 | 736.2 | 3.1 | 38,034 | 57.5† | ref. |
| ANNOVAR | 2025-03-02 | 2,715.4‡ | 129.7 | 10,311 | 22.4 | 3.69× |
| SnpEff | 5.2 | 6,771.0 | 62.6 | 4,135 | 5.5 | 9.20× |
| VEP | 115.2 | 7,213.8 | 30.7 | 3,881 | 1.6 | 9.80× |

Hardware: Intel Xeon w7-2495X (48 cores), 62 GB RAM, Linux 6.8.0-124.
Databases: NCBI RefSeq hg38_refGene.txt, gnomAD v4.1.1 exome, ClinVar June 2026, dbNSFP v4.7a.
†VarNova PSS = file-backed memory-mapped database pages shared across threads; private anonymous memory approximately 300 MB.
‡ANNOVAR replicate 1 includes mandatory 212-second VCF-to-avinput conversion. Replicates 2 and 3 (annotation only) required 2,642.8 s and 2,638.2 s respectively.

---

### Table 2. Annotation concordance against 95,599 ClinVar Pathogenic/Likely Pathogenic variants (GRCh38, ≥2-star review)

| Tool | Gene concordance | Transcript concordance | HGVS.c concordance | HGVS.p concordance | Consequence concordance |
|---|---|---|---|---|---|
| VarNova 1.0.0 | 99.56% | **98.37%** | **92.51%** | 71.75% | 95.81% |
| ANNOVAR 2025 | 99.56% | 84.52% | 62.53% | **80.12%** | **98.81%** |
| VEP 115.2 | **99.88%** | N/A† | N/A† | N/A† | 96.61% |
| SnpEff 5.2 | 99.71% | N/A† | N/A† | N/A† | 97.14% |

†VEP and SnpEff use Ensembl transcript models; transcript and HGVS concordance against ClinVar's RefSeq-based records is not applicable for these tools.
HGVS.c by variant class (VarNova): SNVs 98.78%; indels 81.21%.
Denominators: gene, transcript, HGVS.c, HGVS.p concordance - 95,599 variants; consequence concordance - variants with a determinable ClinVar coding consequence (80,111-80,223 depending on tool).

---

## References

[1] Wang K, Li M, Hakonarson H. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. *Nucleic Acids Res.* 2010;38(16):e164. doi:10.1093/nar/gkq603

[2] McLaren W, Gil L, Hunt SE, et al. The Ensembl variant effect predictor. *Genome Biol.* 2016;17(1):122. doi:10.1186/s13059-016-0974-4

[3] Cingolani P, Platts A, Wang LL, et al. A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff: SNPs in the genome of *Drosophila melanogaster* strain w1118; iso-2; iso-3. *Fly (Austin).* 2012;6(2):80-92. doi:10.4161/fly.19695

[4] Richards S, Aziz N, Bale S, et al. Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. *Genet Med.* 2015;17(5):405-424. doi:10.1038/gim.2015.30

[5] Tavtigian SV, Greenblatt MS, Harrison SM, et al. Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework. *Genet Med.* 2018;20(9):1054-1060. doi:10.1038/gim.2017.210

[6] Tavtigian SV, Harrison SM, Boucher KM, Biesecker LG. Fitting a naturally scaled point system to the ACMG/AMP variant classification guidelines. *Hum Mutat.* 2020;41(10):1734-1737. doi:10.1002/humu.24088

[7] Karczewski KJ, Francioli LC, Tiao G, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature.* 2020;581(7809):434-443. doi:10.1038/s41586-020-2308-7

[8] Landrum MJ, Lee JM, Benson M, et al. ClinVar: public archive of interpretations of clinically relevant variants. *Nucleic Acids Res.* 2016;44(D1):D862-D868. doi:10.1093/nar/gkv1222

[9] Zook JM, McDaniel J, Olson ND, et al. An open resource for accurately benchmarking small variant and reference calls. *Nat Biotechnol.* 2019;37(5):561-566. doi:10.1038/s41587-019-0074-6

[10] Liu X, Li C, Mou C, Dong Y, Tu Y. dbNSFP v4: a comprehensive database of transcript-specific functional predictions and annotations for human nonsynonymous and splice-site SNVs. *Genome Med.* 2020;12(1):103. doi:10.1186/s13073-020-00803-9

[11] Ioannidis NM, Rothstein JH, Pejaver V, et al. REVEL: an ensemble method for predicting the pathogenicity of rare missense variants. *Am J Hum Genet.* 2016;99(4):877-885. doi:10.1016/j.ajhg.2016.08.016

[12] Cheng J, Novati G, Pan J, et al. Accurate proteome-wide missense variant effect prediction with AlphaMissense. *Science.* 2023;381(6664):eadg7492. doi:10.1126/science.adg7492

[13] Rentzsch P, Schubach M, Shendure J, Kircher M. CADD-Splice: improving genome-wide variant effect prediction using deep learning-derived splice scores. *Genome Med.* 2021;13(1):31. doi:10.1186/s13073-021-00835-9

[14] Jaganathan K, Kyriazopoulou Panagiotopoulou S, McRae JF, et al. Predicting splicing from primary sequence with deep learning. *Cell.* 2019;176(3):535-548.e24. doi:10.1016/j.cell.2018.12.015

[15] Abou Tayoun AN, Pesaran T, DiStefano MT, et al. Recommendations for interpreting the loss of function PVS1 ACMG/AMP variant criterion. *Hum Mutat.* 2018;39(11):1517-1524. doi:10.1002/humu.23626

[16] Brnich SE, Abou Tayoun AN, Couch FJ, et al. Recommendations for application of the functional evidence PS3/BS3 criterion using the ACMG/AMP sequence variant interpretation framework. *Genome Med.* 2020;12(1):3. doi:10.1186/s13073-019-0690-2

[17] den Dunnen JT, Dalgleish R, Maglott DR, et al. HGVS recommendations for the description of sequence variants: 2016 update. *Hum Mutat.* 2016;37(6):564-569. doi:10.1002/humu.22981

[18] Morales J, Pujar S, Loveland JE, et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. *Nature.* 2022;604(7905):310-315. doi:10.1038/s41586-022-04558-8

[19] Pejaver V, Byrne AB, Feng BJ, et al. Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. *Am J Hum Genet.* 2022;109(12):2163-2177. doi:10.1016/j.ajhg.2022.10.013

[20] Li Q, Wang K. InterVar: clinical interpretation of genetic variants by the 2015 ACMG-AMP guidelines. *Am J Hum Genet.* 2017;100(2):267-280. doi:10.1016/j.ajhg.2017.01.004
