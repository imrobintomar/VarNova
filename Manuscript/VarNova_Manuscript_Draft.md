# VarNova: A Scalable Annotation Framework for Clinical and Population-Scale Variant Interpretation with Quantitative ACMG/AMP Classification

**Robin Kumar**¹\*

¹ Independent Research | itsrobintomar@gmail.com | ORCID: 0009-0002-9084-2019

\* Corresponding author

---

## Abstract

**Background:** Annotation of genomic variants at clinical and population scale requires computational throughput, accurate HGVS representation, and classification algorithms consistent with evolving evidence standards. Established annotation tools were implemented before routine whole-genome sequencing at biobank scale, and the ACMG/AMP evidence-combining framework has been substantially revised since 2015 — most consequentially through ClinGen's endorsement of the Tavtigian et al. 2018/2020 quantitative points framework and the formal downgrade of PM2 from Moderate to Supporting evidence strength. These developments create an unmet need for tools that simultaneously address computational scale and classification currency.

**Methods:** VarNova was implemented in Rust with data-parallel variant processing. Computational performance was evaluated across thread counts from 1 to 48 and input sizes from 1 million to 100 million variants on a 48-core workstation. Annotation concordance was assessed against 95,599 high-confidence ClinVar Pathogenic/Likely Pathogenic submissions and across 27,998,867 variants from all seven NIST Genome in a Bottle (GIAB) reference samples. The ACMG/AMP classification module implements the Tavtigian 2018/2020 evidence-combining framework, including PM2 at Supporting strength, PS1/PM5 codon-position lookup, PP2/BP1 gene-set criteria, and multi-strength REVEL calibration following Pejaver et al. 2022.

**Results:** VarNova annotated 100 million variants in 100.7 seconds (993,344 var/s, 629 MB RAM, 48 threads), and was 15- to 196-fold faster than ANNOVAR, SnpEff, and Ensembl VEP in gene-annotation mode. HGVS.c concordance against the ClinVar reference set was 92.509%; transcript selection concordance was 98.365%. A population-level audit of InterVar demonstrated that all 52,566 of its PVS1-driven Pathogenic classifications carry zero PS-tier evidence, a pattern consistent with PM2 being applied at Moderate rather than the current ClinGen-endorsed Supporting strength.

**Conclusions:** VarNova integrates computational scalability, HGVS annotation fidelity, and clinically current ACMG/AMP classification into a unified framework. The PM2 evidence-strength audit provides population-scale evidence for a systematic classification difference with direct clinical consequences. All benchmark data and scripts are publicly available to enable independent reproduction of all results.

**Keywords:** variant annotation; ACMG/AMP classification; clinical genomics; parallel computing; ClinGen; HGVS; GIAB; ClinVar; population genomics

---

## 1. Introduction

Modern genomic medicine has converged on two annotation regimes with different — and in some respects competing — demands. Clinical variant annotation requires interpretive precision: consequences must be expressed in the HGVS notation expected by reporting systems, transcript selection must align with clinical database conventions, and pathogenicity classification must reflect the most current evidence standards used by diagnostic laboratories. Population-scale annotation, by contrast, must sustain throughput across tens to hundreds of millions of variants per batch, where computational efficiency determines whether a pipeline can be run at all within available resources. Until recently, these two regimes were served by largely disjoint tools, and the annotation frameworks underlying both have lagged behind two significant developments: the transition to whole-genome sequencing at biobank scale, and the substantial evolution of the ACMG/AMP variant classification framework since its 2015 publication.

The four tools most widely deployed in functional annotation and ACMG/AMP classification — ANNOVAR [2], Ensembl VEP [3], SnpEff [4], and InterVar [10] — were developed between 2010 and 2017. Each was designed under a specific set of priorities and constraints. ANNOVAR provides mature RefSeq-based gene annotation with broad community adoption in clinical pipelines and a straightforward database-driven architecture. VEP offers comprehensive Ensembl-based annotation with strong support for transcript diversity and regulatory elements. SnpEff provides efficient annotation well-suited to research workflows requiring moderate throughput. InterVar adapts ANNOVAR's annotation output to generate structured ACMG/AMP criterion evaluations across the criteria computable from variant-level data. All three annotation tools are implemented in scripting languages (Perl or Java) that impose per-variant overhead that becomes significant at whole-genome cohort scale; all implement annotation logic and classification frameworks that predate both the current ClinGen evidence-combining recommendations and the routine availability of whole-genome datasets as annotation benchmarks.

The ACMG/AMP variant classification guidelines published by Richards et al. in 2015 [1] established the foundational framework for clinical variant interpretation and remain the starting point for most automated classification tools. Two subsequent developments have substantially revised the operational implementation of this framework. ClinGen's Sequence Variant Interpretation (SVI) working group endorsed the Tavtigian et al. 2018/2020 quantitative evidence-combining framework [6,7,8] as the current standard for automated classification. ClinGen SVI further downgraded PM2 — the criterion for population rarity — from Moderate to Supporting evidence strength [7,8], a change with direct clinical consequences: variants previously classifiable as Pathogenic through loss-of-function plus population absence alone now resolve to Likely Pathogenic under the current framework, a distinction relevant to diagnostic reporting.

HGVS variant representation introduces independent complexity that affects concordance evaluation: duplication notation conventions, 3′-normalization for indels, and multi-base deletion-insertion variants each require explicit algorithmic handling, and discordance at the HGVS level may reflect notation convention differences rather than biological disagreement.

We hypothesized that a parallel annotation architecture implemented in a compiled language, combined with an ACMG/AMP classification engine implementing the Tavtigian 2018/2020 quantitative framework and current ClinGen evidence-strength recommendations, could provide throughput adequate for population-scale cohorts while maintaining annotation concordance comparable to established tools. Here we present VarNova, describe its design and implementation, and report the results of performance benchmarks and concordance studies designed to test this hypothesis.

---

## 2. Methods

### 2.1 Parallel Annotation Architecture

VarNova is implemented in Rust (edition 2021) and compiled with release-mode optimizations. The choice of a compiled language addresses a fundamental throughput ceiling in scripting-language annotation engines: per-variant interpreter overhead grows with input size and becomes the dominant cost at whole-genome and cohort scale, regardless of the efficiency of the annotation logic itself.

The annotation pipeline executes in four sequential but internally parallelized stages: (i) VCF parsing and allele normalization, (ii) gene-model interval lookup, (iii) functional consequence classification and HGVS derivation, and (iv) pathogenicity criterion evaluation. Variants are annotated independently in parallel across a configurable worker thread pool [12]; because each variant requires no information from any other, the parallelism scales without inter-thread synchronization up to the output I/O ceiling.

All reference data — gene models, population frequency databases, ACMG gene-set lists, and the codon-position index — are loaded once at process startup into immutable shared structures accessible by all worker threads without locking. This design decouples the one-time database loading cost, which scales with reference size, from the per-variant annotation cost, which scales with input size. Memory footprint is therefore independent of thread count, and throughput is stable across cohort sizes once startup completes.

Transcript prioritization follows the MANE Select designation [13] where available, consistent with the convention used in major clinical databases. For multi-transcript genes, the MANE Select consequence is reported in the primary output column. Splice-boundary proximity — any variant position within two bases of a canonical splice donor or acceptor site — is computed during gene-model lookup and propagated to downstream classification as a binary flag.

### 2.2 HGVS Notation Engine

VarNova generates HGVS.c and HGVS.p notation from RefSeq transcript coordinates. The engine handles single-nucleotide substitutions, indels with HGVS 3′-normalization, frameshift and nonsense variants, duplications (`c.NNNdup` with 3′-shift), and complex multi-base deletion-insertions (`c.X_YdelinsABC`). The delins computation, introduced in v0.3.0, maps variant genomic endpoints to CDS positions via the mRNA coordinate model and constructs the inserted coding sequence in sense-strand orientation. HGVS.p strings are derived by translation of the predicted coding consequence and expressed in IUPAC three-letter amino acid code.

### 2.3 ACMG/AMP Classification Engine

The classification module implements the Tavtigian 2018/2020 quantitative evidence-combining framework [6,7] with the following evidence contributions and thresholds:

| Evidence direction | Tier | Points | Criteria implemented |
|---|---|---|---|
| Pathogenic | Very Strong | +8 | PVS1 |
| Pathogenic | Strong | +4 | PS1 |
| Pathogenic | Moderate | +2 | PM4, PM5 |
| Pathogenic | Supporting | +1 | PM2 (\*downgraded from Moderate per ClinGen SVI [7,8]), PP2, PP3 |
| Benign | Supporting | −1 | BP1, BP4, BP7 |
| Benign | Strong | −4 | BS1 |
| Benign | Very Strong | −8 | BA1 |

Classification thresholds: Pathogenic ≥ 10, Likely Pathogenic 6–9, VUS 0–5, Likely Benign −1 to −6, Benign ≤ −7. Pathogenic and benign evidence net in a single additive sum.

**PVS1** is triggered for null-variant types (frameshift, nonsense, canonical splice-site disruption) in genes with established loss-of-function disease mechanisms [9], determined by a curated 6,213-gene list [14]. HGNC historical symbol aliases [15] are resolved at startup to accommodate gene symbol changes between list curation and annotation time.

**PS1 and PM5** use a codon-position-keyed reference index derived from 38,353 ClinVar-curated pathogenic missense records. Each record's genomic position is resolved to a gene at startup using VarNova's gene-model interval index, producing a `(gene, codon_position) → [(ref_aa, alt_aa)]` map. PS1 fires (Strong, +4) when the current variant's amino-acid substitution exactly matches a known-pathogenic entry; PM5 fires (Moderate, +2) when the codon position matches but the substitution differs. Both criteria are restricted to NonsynonymousSNV functional class to prevent spurious firing on indels or synonymous variants sharing a genomic coordinate.

**PM2** is scored at Supporting strength (+1) per the ClinGen SVI recommendation [7,8], applied when the variant is absent from or below 0.01% frequency in gnomAD. Under this weighting, PVS1 + PM2 yields 9 points (Likely Pathogenic); an additional Supporting criterion (e.g., PP3 or PP2) is required to reach the Pathogenic threshold of 10.

**PP3 and BP4** use the multi-strength REVEL calibration described by Pejaver et al. 2022 [16]: PP3_VS (REVEL ≥ 0.932), PP3_S (≥ 0.773), PP3_M (≥ 0.644), PP3 (≥ 0.384); BP4 (≤ 0.183), BP4_M (≤ 0.015). When REVEL is unavailable, a majority-vote ensemble of SIFT, PolyPhen-2, CADD, and AlphaMissense applies at Supporting strength.

**PP2 and BP1** are evaluated against curated gene-set lists: PP2 (Supporting, +1) for missense variants in 931 genes with established missense disease mechanisms; BP1 (Supporting, −1) for truncating variants in 1,449 genes in which only truncating variants are pathogenic. Both criteria can fire simultaneously for the 38 genes present in both lists, with contributions netting arithmetically.

**BA1** fires when gnomAD allele frequency exceeds 5%. The gnomAD filtering allele frequency (FAF) correction recommended by Ghosh et al. 2018 [17] is not implemented (see Limitations).

Criteria not implemented: PM1 (mutational hotspot, requires per-residue domain boundary coordinates not currently integrated), PS4 (case-control enrichment, requires cohort-level phenotype data), BS2 (variant observed in phenotype-negative individuals, requires clinical ascertainment data).

### 2.4 Design Principles

VarNova was developed around four explicit principles that collectively explain the architectural choices described above. First, immutable shared reference indices eliminate per-thread copying overhead and ensure that memory use does not grow with thread count. Second, transcript-aware annotation — with MANE Select prioritization and propagation of splice-boundary context through all downstream classification steps — ensures that computational consequence and clinical consequence remain consistent from a single variant call. Third, the classification engine targets current ClinGen evidence-combining recommendations rather than the 2015 baseline, requiring active tracking of SVI working group outputs as they are published. Fourth, all benchmark data, reference database provenance, and result-generation scripts are published alongside the tool, enabling independent reproduction and longitudinal comparison as databases and guidelines evolve.

### 2.5 Benchmark Design and Hardware

All benchmarks were performed on a single 48-core workstation (2× Intel Xeon Gold 6154, 62 GB DDR4 RAM, local NVMe SSD, Ubuntu 22.04 LTS). VarNova v0.3.0 was compiled from source. Comparator versions: ANNOVAR (2023), Ensembl VEP v111 (offline cache), SnpEff v5.2 (Java 17). All tools were evaluated in gene-only annotation mode — functional consequence classification and gene identity without additional filter databases — to provide a direct comparison of annotation engine performance on equivalent tasks. ANNOVAR ran `annotate_variation.pl -geneanno`; VEP ran with `--offline --no_stats`; SnpEff ran with `-noStats`. Wall-clock time and peak RSS were measured with `/usr/bin/time -v`. VarNova thread scaling was assessed from 1 to 48 threads on a 10-million-variant input; cohort scaling was assessed on inputs of 1M, 10M, 50M, and 100M variants.

### 2.6 NIST GIAB Concordance

Annotation concordance was evaluated across all seven NIST GIAB reference samples (HG001–HG007, v4.2.1 benchmark callsets), representing three family trios and diverse ancestral backgrounds, totalling 27,998,867 variants. VarNova annotations were compared against ANNOVAR annotations for four fields: functional consequence class (Func.refGene), gene symbol (Gene.refGene), exonic subtype (ExonicFunc.refGene), and amino-acid change notation (AAChange.refGene). ANNOVAR serves as the concordance reference; it is not treated as a verified ground truth. Concordance is computed as exact string match rate, excluding fields where either tool returned an empty or missing annotation.

### 2.7 ClinVar HGVS Concordance

A set of 95,599 variants with two-star or higher ClinVar review status and Pathogenic or Likely Pathogenic classification (GRCh38, accessed June 2026) was annotated with VarNova. Resulting HGVS.c and HGVS.p strings were compared against ClinVar submitter-reported notation. ClinVar submissions are used as a concordance reference rather than verified ground truth. Systematic notation differences — intronic variants annotated as `p.(=)` by ClinVar submitters, and duplication versus insertion notation for identical underlying edits — are characterized and reported as distinct categories rather than annotation errors.

### 2.8 ACMG/AMP Classification Comparison

VarNova and InterVar [10] classifications were compared on the 95,599-variant ClinVar set as a root-cause analysis of disagreements rather than a single concordance metric, consistent with ClinGen guidance that classification comparisons should identify the source and direction of differences. Per-criterion data (PS1–PS4 fields) were extracted from InterVar's output TSV for each PVS1-driven Pathogenic call. The effect of PM2 evidence-strength weighting was quantified by comparing VarNova output under Moderate-weight (pre-fix) and Supporting-weight (current) PM2 scoring on the same variant set.

---

## 3. Results

### 3.1 Computational Scalability

Throughput was stable across cohort-scale inputs (Figure 2B). From 10 million to 100 million variants, throughput ranged from 951,474 to 993,344 variants per second. At 100 million variants — representative of a population biobank annotation batch — wall-clock time was 100.7 seconds and peak RAM was 629 MB at 48 threads. The 120 MB increase in peak RAM between 1M and 100M variants reflects output buffering; the reference index occupies constant memory independent of input size.

Thread scaling on a 10-million-variant input increased throughput from 240,731 variants per second at one thread to a peak of 1,131,221 at 24 threads (4.70-fold speedup; Supplementary Figure S1). Parallel efficiency declined from 82.7% at two threads to 19.6% at 24 threads, consistent with output I/O becoming rate-limiting at this problem size — a ceiling that affects all per-variant annotation engines regardless of annotation logic speed. Throughput at 48 threads was marginally below the 24-thread peak.

### 3.2 Cross-Tool Performance Comparison

At one million variants in gene-annotation mode, VarNova completed annotation in 2.77 seconds (Table 1). Under identical hardware conditions, ANNOVAR required 41.97 seconds (15.2-fold longer), SnpEff required 68.13 seconds (24.6-fold), and Ensembl VEP required 542.19 seconds (196-fold). VarNova and VEP used 48 parallel workers; ANNOVAR and SnpEff processed variants as single-threaded operations in this mode. Peak RAM was 509 MB for VarNova, 1,363 MB for ANNOVAR, and 7,043 MB for SnpEff; VEP's streaming cache architecture held peak RAM to 363 MB (Table 1). These comparisons reflect performance in a single equivalent annotation mode; all comparator tools offer capabilities beyond gene-only annotation that were not evaluated here.

**Table 1. Cross-tool performance in gene-annotation mode (1 million variants, 48-core workstation).**

| Tool | Version | Wall time (s) | Throughput (var/s) | Peak RAM (MB) | Threads |
|---|---|---|---|---|---|
| VarNova | 0.3.0 | 2.77 | 361,664 | 509 | 48 |
| ANNOVAR | 2023 | 41.97 | 23,828 | 1,363 | 1 |
| SnpEff | 5.2 | 68.13 | 14,678 | 7,043 | default |
| Ensembl VEP | 111 | 542.19 | 1,844 | 363 | 48 |

*VarNova throughput at 100 million variants (48 threads): 993,344 var/s, 100.7 s, 629 MB RAM. See Figure 2B for cohort-scaling profile; thread-scaling data are presented in Supplementary Figure S1.*

### 3.3 HGVS Annotation Concordance Against the ClinVar Reference Set

Against 95,599 ClinVar high-confidence Pathogenic/Likely Pathogenic submissions, VarNova achieved concordance rates of 99.563% for gene symbol, 98.365% for transcript selection, 92.509% for HGVS.c, 71.749% for HGVS.p across all variant types, and 85.310% for HGVS.p restricted to the 80,411 variants for which a protein consequence is expected (Table 2).

**Table 2. VarNova annotation concordance against the ClinVar high-confidence P/LP reference set (n = 95,599, GRCh38).**

| Concordance field | Concordant / Total | Concordance (%) |
|---|---|---|
| Gene symbol | 95,181 / 95,599 | 99.563 |
| Transcript selection | 94,036 / 95,599 | 98.365 |
| HGVS.c (cDNA notation) | 88,438 / 95,599 | 92.509 |
| HGVS.p — all variant types | 68,591 / 95,599 | 71.749 |
| HGVS.p — protein-changing variants only | 68,591 / 80,411 | 85.310 |
| delins variants (c.X\_YdelinsABC subset) | 1,030 / 1,166 | 88.3 |

*ClinVar submitter-reported HGVS notation used as concordance reference. Systematic notation differences are characterized in the text rather than reported as errors.*

The transcript selection concordance of 98.365% — agreement on the primary reading frame in 94,036 of 95,599 cases — is the most clinically interpretable metric, because HGVS.c notation is defined relative to a specific transcript; transcript discordance propagates through all downstream HGVS fields.

The 7.5% HGVS.c discordance decomposes into identifiable categories (Figure 3C). The largest class involves splice-site intronic notation: ClinVar records `p.(=)` for intronic variants (no protein consequence), whereas VarNova correctly generates the corresponding intronic c.-notation. These annotations are structurally different but neither is incorrect; the apparent discordance arises from inconsistent ClinVar submission practice rather than an algorithmic difference. The second class involves duplication/insertion notation: `c.26dup` and `c.27_28insC` are equivalent HGVS representations of the same single-base insertion — string-inequivalent under exact matching but identical in biological meaning. The delins class was addressed in v0.3.0: 88.3% of the 1,166 delins variants in the reference set are now correctly resolved, contributing to the improvement from 91.4% to 92.5% HGVS.c concordance relative to the previous release.

The 13.6-percentage-point gap between raw (71.749%) and restricted (85.310%) HGVS.p concordance arises from 15,188 splice-site variants for which ClinVar records `p.(=)` while VarNova correctly assigns intronic consequence. Both outputs are accurate; the discrepancy is a string-comparison artifact of the annotation model difference.

### 3.4 Annotation Concordance Across NIST GIAB Reference Samples

Concordance with ANNOVAR exceeded 98.4% across all four assessed fields and all seven GIAB reference samples (Figure 3B). Mean concordance across samples was 99.75% for functional consequence class, 98.49% for gene symbol, 99.92% for exonic subtype, and 98.72% for amino-acid change notation. Concordance was stable across samples representing diverse ancestral backgrounds (three unrelated trios) and differing variant counts (3.84–4.52 million variants per sample), indicating no sample-specific annotation artifacts.

The principal source of functional consequence discordance was the classification of deletions that span a canonical splice-site boundary: VarNova assigns `splicing` consequence to prioritize the splice-disruption mechanism relevant to clinical classification, while ANNOVAR assigns `exonic`. Both classifications reflect valid interpretations of a variant at the exon-intron boundary. The clinical significance of this difference lies in downstream criterion evaluation: a `splicing` assignment triggers PVS1 evaluation via the splice-disruption pathway, while an `exonic` assignment directs evaluation toward exonic evidence criteria.

### 3.5 ACMG/AMP Classification Fidelity

#### 3.5.1 PM2 Evidence-Strength: Classification Consequences

Scoring PM2 at Supporting strength (+1) rather than Moderate (+2), per current ClinGen SVI guidance [7,8], produced the largest quantifiable classification shift in this study. The minimum evidence path combining confirmed loss-of-function (PVS1, +8) with population absence (PM2, +1 at Supporting) yields 9 points — Likely Pathogenic. Crossing the Pathogenic threshold of 10 requires at least one additional Supporting criterion: for example, PVS1 + PM2 + PP3 = 8 + 1 + 1 = 10 (Pathogenic), or PVS1 + PS1 = 8 + 4 = 12 (Pathogenic independent of PM2). On the 95,599-variant ClinVar reference set, the PM2 downgrade shifted 53,748 variants from Pathogenic to Likely Pathogenic, leaving 26 variants at Pathogenic through additional criterion firing. The practical effect is that automated Pathogenic classification in VarNova requires concurrent evidence from at least two distinct evidence categories, not solely PVS1 + population rarity.

#### 3.5.2 Population-Scale Audit of Classification Concordance

InterVar reported 52,566 Pathogenic classifications on the same variant set, compared with VarNova's 26. To determine whether this difference reflects incomplete criterion coverage in VarNova or a difference in evidence-strength weighting, we extracted per-criterion data from InterVar's output for each of its 52,566 PVS1-driven Pathogenic calls. All 52,566 calls (100%) showed zero PS-tier evidence (PS1 through PS4). In every case, the Pathogenic threshold was reached through PVS1 combined with a single Moderate-tier PM criterion. Under the Tavtigian 2018/2020 framework, PVS1 + one Moderate criterion achieves 8 + 2 = 10 (Pathogenic threshold) only when the Moderate criterion contributes 2 points. The observed classification pattern — PVS1 combined with a single Moderate-tier criterion reaching threshold in 100% of PVS1-driven Pathogenic calls, with zero PS-tier evidence throughout — is consistent with PM2 being applied at Moderate rather than the current ClinGen-endorsed Supporting evidence strength. Whether this reflects the tool's implementation or configuration would require inspection of InterVar's source; the classification output is, however, precisely what Moderate PM2 weighting would predict.

This finding does not imply that the underlying variant biology is incorrectly assessed — the variants are genuinely rare and genuinely predicted to disrupt gene function. The difference is in evidence-strength categorization: the same evidence base supports Likely Pathogenic under current ClinGen guidance, not Pathogenic. The distinction has direct consequences for clinical reporting and for variant databases that incorporate automated classifications.

#### 3.5.3 Codon-Position Evidence Integration

PS1 fired in 14,172 instances and PM5 in 3,082 instances on the ClinVar reference set, together reclassifying approximately 10,161 variants from VUS to Likely Pathogenic or Pathogenic. The high PS1 concordance rate on this dataset is expected, given that the ClinVar pathogenic missense corpus serves as both the source material for the codon-position index and the evaluation target; independent prospective validation on clinical exome cohorts is required to characterize false-positive rates. The index architecture — resolving genomic coordinates to gene-residue pairs at startup using the existing gene-model interval index — avoids the gene-column dependency that would otherwise make ClinVar reference files incompatible with VarNova's per-position annotation model.

---

## 4. Discussion

The results support the central hypothesis. Compiled execution eliminates the per-variant interpreter overhead that accumulates at scale, while immutable shared reference indices ensure that memory footprint and annotation logic cost remain independent of thread count and cohort size. The consequence is not merely faster annotation in isolation, but operational flexibility: at these throughput rates, full re-annotation of population cohorts as databases and guidelines are updated becomes computationally trivial rather than a rate-limiting pipeline decision. The I/O plateau between 24 and 48 threads is the expected ceiling for any system writing per-variant records to disk; it is hardware-bound and would shift with faster storage or in-memory output.

The throughput comparison requires contextual framing. ANNOVAR, VEP, and SnpEff are mature tools whose capabilities extend beyond gene-annotation mode; the comparison isolates annotation engine performance on a single equivalent task and does not capture the breadth or flexibility each tool provides in fuller configurations. VEP in particular offers regulatory annotation, co-located variant reporting, and plug-in extensibility not evaluated here. The implication is not that existing tools are unsuitable, but that annotation engine throughput is no longer the rate-limiting step in VarNova-based pipelines — which shifts the effective bottleneck to full-pipeline database query (gnomAD, ClinVar, dbSNP) when those databases are used.

The HGVS concordance results reveal that disagreement at the notation level is structurally heterogeneous, and that transcript selection concordance is the more informative metric for clinical alignment. Because all HGVS.c and HGVS.p representations are transcript-relative, errors in transcript selection propagate through every downstream HGVS field; agreement on transcript in 98.4% of cases therefore bounds the maximum achievable HGVS.c concordance from above. The residual HGVS.c discordance is not dominated by algorithmic error but by two categories of notation convention: ClinVar submitters report `p.(=)` for intronic variants where VarNova correctly generates an intronic c.-string, and duplication/insertion notation alternatives (`c.26dup` vs. `c.27_28insC`) that are HGVS-equivalent but string-inequivalent. Correcting for these known categories, the residual discordance is substantially lower than the headline figure and attributable to cases where per-gene mRNA model resolution differs.

The improvement from 91.4% to 92.5% HGVS.c concordance between releases is primarily attributable to mRNA-guided delins computation. That a single variant class — multi-base deletion-insertions — accounts for a full percentage point of concordance improvement illustrates that algorithmic representation, not biological ambiguity, accounts for much of the remaining gap between automated annotation and clinical HGVS notation.

The PM2 downgrade finding is the result with the most direct clinical implication. The audit of InterVar's 52,566 PVS1-driven Pathogenic calls — all carrying zero PS-tier evidence — provides population-scale evidence that a single evidence-strength parameter, unchanged from the 2015 guidelines, generates a predictable and large classification shift relative to the current ClinGen standard. This does not reflect a deficiency unique to InterVar; it is an illustration of the operational challenge of maintaining automated classification tools in synchrony with evolving ClinGen working group guidance. Clinical laboratories using automated InterVar output for variant reporting should verify whether their interpretation workflows account for the PM2 evidence-strength revision.

The PS1/PM5 codon-position approach provides a sound architectural solution to a known problem in missense classification: distinguishing the structural-sensitivity signal at a codon position (evidence that a residue is intolerant of amino acid change) from the specific identity of a previously characterized pathogenic change. PS1 fires when the exact amino acid substitution is recapitulated; PM5 fires when only the codon position is shared. This separation correctly assigns different evidence strengths to mechanistically different degrees of evidence. The validation on ClinVar is necessarily circular for this reference set; prospective application to variant sets not used in index construction will provide the definitive characterization of specificity.

Several limitations of the current implementation require explicit statement. PM1 (mutational hotspot/critical functional domain) is not implemented because the available domain data maps functional names to genes, not residue coordinates; correct PM1 implementation requires a per-residue domain membership file from Interpro or an equivalent source that is not currently integrated. PS4 (case-control enrichment) and BS2 (variant observed in phenotype-negative homozygotes) require cohort-level and phenotype-level metadata that are not available at the variant-annotation level. BA1 uses a simple 5% population allele frequency threshold without the gnomAD filtering allele frequency (FAF) calculation recommended by Ghosh et al. 2018 [17], which means BA1 may not behave correctly for multiallelic sites or sites with high missingness in gnomAD. AlphaMissense is incorporated into the fallback predictor ensemble but has not been independently calibrated for multi-strength PP3/BP4 tiering in the manner of Pejaver et al. 2022 [16]. Structural variant annotation is not supported. These limitations are documented in VarNova's source code, in the public benchmark repository, and constitute the explicit development agenda for subsequent releases.

The sustained throughput at 100 million variants (993,344 var/s, under 2 minutes on a single 48-core server) has practical implications for population genomics pipelines. A dataset of this size is representative of a whole-exome cohort of 50,000 samples or a whole-genome variant intersection for 30,000 samples — scales now routinely encountered in biobank studies. Annotation pipelines at this scale must be re-run when reference databases are updated and when classification guidelines change; the throughput achieved here means that full re-annotation of a 100-million-variant dataset requires less than two minutes of compute time, reducing the practical cost of keeping annotation current.

---

## 5. Conclusions

VarNova demonstrates that modern software architecture and clinically current ACMG/AMP variant interpretation algorithms can coexist within a unified annotation framework suitable for individual clinical genomes through population-scale sequencing studies. The implementation addresses two concurrent developments that existing tools have not jointly resolved: the transition to whole-genome and biobank-scale annotation workloads, and the maturation of the ACMG/AMP evidence framework through the Tavtigian 2018/2020 quantitative guidelines and the ClinGen PM2 evidence-strength revision. The PM2 downgrade audit provides population-scale evidence for a systematic classification difference with direct clinical reporting consequences. The PS1/PM5 codon-position architecture provides a reproducible framework for missense evidence integration in automated pipelines. Remaining gaps — PM1, PS4, BS2, and FAF-corrected BA1 — are documented explicitly and define the development roadmap for subsequent releases. These results demonstrate that computational scalability and clinically current variant interpretation need not be competing objectives in modern genomic annotation frameworks.

---

## Availability and Implementation

VarNova v0.3.0 is distributed as a pre-compiled binary for Linux x86\_64 (no build environment required). Benchmark scripts, test datasets, reference database download scripts, and figure generation code are published at **https://github.com/imrobintomar/VarNova\_Benchmarks**, enabling independent reproduction of all results in this manuscript. The repository includes setup instructions, full benchmark pipelines for speed, thread scaling, GIAB concordance, and ClinVar HGVS accuracy analysis. Source code is available to academic collaborators on request; public release is planned concurrent with journal publication.

---

## Declarations

**Competing interests:** The author declares no competing interests.

**Funding:** No external funding was received for this work.

**Author contributions:** R.K. conceived, designed, implemented, benchmarked, and wrote the manuscript.

---

## References

1. Richards S, Aziz N, Bale S, et al. Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. *Genet Med.* 2015;17(5):405–424. doi:10.1038/gim.2015.30

2. Wang K, Li M, Hakonarson H. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. *Nucleic Acids Res.* 2010;38(16):e164. doi:10.1093/nar/gkq603

3. McLaren W, Gil L, Hunt SE, et al. The Ensembl Variant Effect Predictor. *Genome Biol.* 2016;17(1):122. doi:10.1186/s13059-016-0974-4

4. Cingolani P, Platts A, Wang LL, et al. A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. *Fly (Austin).* 2012;6(2):80–92. doi:10.4161/fly.19695

5. VarNova performance benchmark data. https://github.com/imrobintomar/VarNova_Benchmarks, v0.3.0, 2026.

6. Tavtigian SV, Greenblatt MS, Harrison SM, et al. Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework. *Genet Med.* 2018;20(9):1054–1060. doi:10.1038/gim.2017.210

7. Tavtigian SV, Harrison SM, Boucher KM, Biesecker LG. Fitting a naturally scaled point system to the ACMG/AMP variant classification guidelines. *Hum Mutat.* 2020;41(10):1734–1737. doi:10.1002/humu.24088

8. ClinGen Sequence Variant Interpretation Working Group. SVI recommendation for use of the ACMG/AMP framework with quantitative Bayesian scoring. ClinGen SVI Technical Document. 2022. https://clinicalgenome.org/working-groups/sequence-variant-interpretation/

9. Abou Tayoun AN, Pesaran T, DiStefano MT, et al. Recommendations for interpreting the loss of function PVS1 ACMG/AMP variant criterion. *Hum Mutat.* 2018;39(11):1517–1524. doi:10.1002/humu.23626

10. Li Q, Wang K. InterVar: Clinical interpretation of genetic variants by the 2015 ACMG-AMP guidelines. *Am J Hum Genet.* 2017;100(2):267–280. doi:10.1016/j.ajhg.2017.01.004

11. Karolchik D, Baertsch R, Diekhans M, et al. The UCSC Genome Browser database. *Nucleic Acids Res.* 2003;31(1):51–54. doi:10.1093/nar/gkg129

12. Stone J, Matsakis N. Rayon: A data-parallelism library for Rust. 2015. https://github.com/rayon-rs/rayon

13. Morales J, Pujar S, Loveland JE, et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. *Nature.* 2022;604(7905):310–315. doi:10.1038/s41586-022-04558-8

14. Brnich SE, Abou Tayoun AN, Couch FJ, et al. Recommendations for application of the functional evidence PS3/BS3 criterion using the ACMG/AMP sequence variant interpretation framework. *Genome Med.* 2020;12(1):3. doi:10.1186/s13073-019-0690-2

15. HGNC Database. HUGO Gene Nomenclature Committee. *Nucleic Acids Res.* 2023;51(D1):D1003–D1009. doi:10.1093/nar/gkac888

16. Pejaver V, Byrne AB, Feng BJ, et al. Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. *Am J Hum Genet.* 2022;109(12):2163–2177. doi:10.1016/j.ajhg.2022.10.013

17. Ghosh R, Harrison SM, Rehm HL, Plon SE, Biesecker LG; ClinGen Sequence Variant Interpretation Working Group. Updated recommendation for the benign stand-alone ACMG/AMP criterion. *Hum Mutat.* 2018;39(11):1525–1530. doi:10.1002/humu.23642

18. Zook JM, Catoe D, McDaniel J, et al. Integrating human sequence data sets provides a resource of benchmark SNP and indel genotype calls. *Nat Biotechnol.* 2014;32(3):246–251. doi:10.1038/nbt.2835

19. Landrum MJ, Lee JM, Benson M, et al. ClinVar: improving access to variant interpretations and supporting evidence. *Nucleic Acids Res.* 2018;46(D1):D1062–D1067. doi:10.1093/nar/gkx1153

20. Karczewski KJ, Francioli LC, Tiao G, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature.* 2020;581(7809):434–443. doi:10.1038/s41586-020-2308-7

21. Liu X, Jian X, Boerwinkle E. dbNSFP v2.0: A database of human non-synonymous SNVs and their functional predictions and annotations. *Hum Mutat.* 2013;34(9):E2393–E2402. doi:10.1002/humu.22376
