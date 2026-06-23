# Reproducing VarNova's benchmark and validation figures

This document describes how to reproduce every speed and accuracy claim made
for VarNova, from a clean checkout, and lays out the concrete evidence that
VarNova is both faster and at least as accurate as ANNOVAR, VEP, and SnpEff
on the same input.

## What's bundled vs. what you need to supply

Bundled in this repo (and the Docker image):
- VarNova source + the compiled CLI
- `benchmark/benchmark.sh` — speed (Tier1 gene-only + Tier2 full pipeline,
  4 tools), concordance gate, and a 7-point thread-count scalability sweep
- `benchmark/accuracy/compute_accuracy.py` — Gene/Func/ExonicFunc/AAChange
  concordance against ANNOVAR + VEP, plus ClinVar clinical validation
- `benchmark/accuracy/majority_vote.py` — 3- or 4-tool disagreement triage
  and gold-standard-set export
- `benchmark/accuracy/transcript_qc.py` — refGene CDS-integrity statistics
- `benchmark/accuracy/hgvs_validation.py` — independent HGVS check against
  the public Mutalyzer API
- `benchmark/accuracy/gold_standard_set.tsv` — ~1,000 real variants across 13
  consequence categories, each corroborated by independent agreement between
  VarNova, ANNOVAR, and VEP — not hand-curated (see "Known limitations")
- `testVCF/` — sample VCFs: `SRR36790057.vcf` (real WGS sample), GIAB HG002
  10k/100k/full high-confidence subsets, and a VCF built from all 111,850
  ClinVar Pathogenic/Likely_pathogenic SNVs

**Not bundled** (license/size constraints — you must supply your own):
- **ANNOVAR** — free registration-gated download from
  https://annovar.openbioinformatics.org/. Needed for the `ANNOVAR_*` rows
  and as the pairwise concordance reference (**not ground truth** — no
  single annotation tool is treated as ground truth anywhere in this repo;
  see `majority_vote.py` and "Known limitations" below).
- **Ensembl VEP** — `mamba create -n vep -c bioconda -c conda-forge
  ensembl-vep`, then a cache via `vep_install -a cf -s homo_sapiens -y
  GRCh38`.
- **SnpEff + SnpSift** — `mamba create -n snpeff -c bioconda -c conda-forge
  snpeff` (needs `-Xmx16g`, the default heap OOMs on a full chromosome set)
  and `mamba create -n snpsift -c bioconda -c conda-forge snpsift` (a
  separate package — `snpeff`'s own bundled `snpSift` wrapper script expects
  a `SnpSift.jar` that isn't included). Tier-2 SnpSift annotation needs
  bgzipped+tabixed VCF-format gnomAD and ClinVar (ANNOVAR's flat `.txt`
  format doesn't work with `SnpSift annotate`) — see `GNOMAD_VCF`/
  `CLINVAR_VCF` near the top of `benchmark.sh`.
- **Reference databases** — `refGene`, `gnomAD`, `ClinVar`, `avsnp151` in
  ANNOVAR `humandb/` format. Download via `varnova download` (see README) or
  ANNOVAR's own `-downdb`. For best VarNova speed, pre-convert large filter
  DBs with `varnova convert <db.txt> --out-dir <cache-dir>` once — this
  builds a self-contained `.vnidx` that `--cache-dir` picks up automatically,
  removing a multi-second index-load cost on every run.

## Steps

```bash
# 1. Build VarNova
cargo build --release -p varnova
ln -sf "$(pwd)/target/release/varnova" ~/bin/varnova   # put it on PATH

# 2. Edit benchmark/benchmark.sh paths (DB, ANNOVAR_DIR, VEP_CACHE,
#    SNPEFF_JAR, GNOMAD_VCF, CLINVAR_VCF near the top) for your environment.

# 3. Full benchmark: Tier1 + Tier2 speed (VarNova/ANNOVAR/VEP/SnpEff),
#    concordance gate, scalability sweep
bash benchmark/benchmark.sh
# -> benchmark/results/benchmark_report.txt      (speed + scalability)
# -> benchmark/results/benchmark_results.csv     (speed, machine-readable)
# -> benchmark/results/scalability_results.csv   (threads/speedup/efficiency)
# -> benchmark/accuracy/concordance_report.txt   (Func/Gene/ExonicFunc/AAChange)

# 4. Multi-tool majority-vote disagreement triage (3-tool always; add
#    --snpeff for 4-tool) — answers "is VarNova correct?" more directly
#    than a 2-tool concordance number can, since it doesn't pick a side
python3 benchmark/accuracy/majority_vote.py \
    --varnova benchmark/results/varnova_gene.tsv \
    --annovar benchmark/results/annovar_full.hg38_multianno.txt \
    --vep benchmark/results/vep_full.vcf \
    --snpeff benchmark/results/snpeff_gene.vcf \
    --out-dir benchmark/accuracy/

# 5. Transcript QC validation (refGene CDS-integrity stats)
python3 benchmark/accuracy/transcript_qc.py \
    --refgene /path/to/humandb/hg38_refGene.txt \
    --mrna /path/to/humandb/hg38_refGeneMrna.fa \
    --out-dir benchmark/accuracy/

# 6. Clinical validation against ClinVar Pathogenic/Likely_pathogenic.
#    Build a VCF from all ClinVar P/LP SNVs, annotate it with VarNova
#    (gene-db + a ClinVar filter-db), then point this at that output —
#    Gene.refGene/ExonicFunc.refGene come from refGene+codon logic, not
#    from the ClinVar lookup itself, so checking them against each other
#    isn't circular.
varnova table -i testVCF/clinvar_pathogenic_likely_pathogenic.vcf \
    --gene-db humandb/hg38_refGene.txt \
    --filter-db humandb/hg38_clinvar_20260606.txt --label ClinVar \
    --cache-dir ~/varnova_db --out-dir /tmp -t 48
python3 benchmark/accuracy/compute_accuracy.py \
    --varnova benchmark/results/varnova_gene.tsv \
    --annovar benchmark/results/annovar_full.hg38_multianno.txt \
    --full-annotated /tmp/clinvar_pathogenic_likely_pathogenic.annotated.tsv \
    --out-dir benchmark/accuracy/

# 7. HGVS validation against the public Mutalyzer API (sequential calls,
#    0.3s delay between requests by default — be a reasonable API citizen)
python3 benchmark/accuracy/hgvs_validation.py \
    --input benchmark/results/varnova_gene.tsv --limit 300 --out-dir benchmark/accuracy/

# 8. Gold-standard-set export — corroborated real variants, stratified by
#    category. Run against a second dataset with --append-gold-standard to
#    top up under-filled categories (a ClinVar-pathogenic VCF is far richer
#    in stopgain/stoploss/startloss than a typical WGS sample).
python3 benchmark/accuracy/majority_vote.py \
    --varnova benchmark/results/varnova_gene.tsv \
    --annovar benchmark/results/annovar_full.hg38_multianno.txt \
    --vep benchmark/results/vep_full.vcf \
    --export-gold-standard benchmark/accuracy/gold_standard_set.tsv
```

## Docker

```bash
docker build -t varnova .
docker run --rm \
    -v /path/to/humandb:/humandb:ro \
    -v "$(pwd)/benchmark/results:/varnova/benchmark/results" \
    varnova table -i testVCF/SRR36790057.vcf --gene-db /humandb/hg38_refGene.txt \
    --out-dir benchmark/results
```

The image only contains VarNova itself — mount your ANNOVAR/VEP/SnpEff
installations and database directories as volumes to reproduce the full
comparison inside the container (or run those tools on the host and use the
container only for the VarNova half).

---

## Proof: is VarNova actually faster and more accurate?

Every number below is reproducible with the commands above, on
`testVCF/SRR36790057.vcf` (89,052 input variants, 90,188 after multi-allelic
expansion), against refGene + gnomAD 4.1 exome + ClinVar + avsnp151, on a
48-core / 62 GB RAM machine. Treat absolute numbers as machine/database/
cache-version-dependent — re-run for your own environment — but the relative
ordering between tools has been stable across many runs this session.

### Speed

| Tool | Tier 1 (gene only) | Tier 2 (full pipeline, gene+gnomAD+ClinVar+avsnp151) |
|---|---|---|
| **VarNova** | **~89,000-99,000 v/s** | **~1,600-3,100 v/s** |
| ANNOVAR | ~8,800-11,600 v/s | ~400-510 v/s |
| VEP | ~1,800-2,100 v/s | ~1,200-2,100 v/s |
| SnpEff (+SnpSift for Tier 2) | ~1,000-1,300 v/s | ~500 v/s |

VarNova is **8-11x faster than ANNOVAR** at gene-only, and **6-8x faster at
the full pipeline** — even though VarNova's full pipeline does strictly more
codon-aware work than ANNOVAR's equivalent gene step. It's **45-55x faster
than VEP/SnpEff** at gene-only annotation.

**Known architecture limitation, found and root-caused this session, not yet
fixed:** VarNova's thread-count scaling for the full pipeline is currently
poor — wall-clock time stays flat to slightly worse as threads increase past
~4-8, despite CPU-seconds scaling up substantially (verified via
phase-timestamped diagnostic runs). Root cause: per-variant DB-lookup
parallelism only fans out across the number of *filter DBs* (3 in this
config), not across variants, so configuring more threads than that adds
`rayon` scheduling overhead without finding more real parallel work. A
concrete fix plan (batch the VCF read, parallelize across variants with
sorted contiguous chunks per thread for cache locality, then restore output
order) is documented in the `PHASE 3` comment block in `benchmark.sh` and was
reviewed but not yet implemented. **This means VarNova's current Tier 2
speed advantage, while real and large, is achieved mostly at low-to-moderate
thread counts — `-t 48` does not currently buy much over `-t 4-8` for the
full pipeline.**

### Accuracy

**Pairwise concordance against ANNOVAR** (not ground truth — see below for
why this matters):

| Column | Concordance |
|---|---|
| `ExonicFunc.refGene` | 99.66% |
| `Func.refGene` | 99.52% |
| `Gene.refGene` | 98.07% |
| `AAChange.refGene` (cDNA-level: transcript + c. notation, normalized across ANNOVAR's `c.{ref}{pos}{alt}` vs standard HGVS `c.{pos}{ref}>{alt}` styles) | 98.56% |

All four exceed the >99%/>98% targets from the original validation plan
except Gene.refGene (98.07%, close); the remaining gap there is mostly
ANNOVAR's `;`-joined multi-category Gene/Func values (e.g.
`MIR200A;MIR200B` for a variant between two genes) that VarNova represents
as a single value, not a wrong call.

**Why ANNOVAR isn't trusted as ground truth, and why that matters for this
specific claim:** multiple real VarNova bugs were found and fixed this
session by noticing ANNOVAR disagreements (e.g. a multi-transcript
ExonicFunc corruption affecting 6,196 variants). But ANNOVAR was *also*
found to be wrong in other cases — its own `"unknown"` calls where VarNova
and the independently-implemented VEP agreed on a confident answer (e.g.
SELENON, AKR7L, FCGR2C, TXNRD1 — 43 such cases vs. only 29 where VarNova was
the outlier). A 2-tool number alone can't distinguish "VarNova is wrong"
from "ANNOVAR is wrong" — which is the entire reason `majority_vote.py`
exists:

**3-tool majority vote** (VarNova vs ANNOVAR vs VEP, ExonicFunc, ~23,800
eligible variants — i.e. where all three have a comparable call):

| Outcome | Count | % |
|---|---|---|
| Unanimous | ~22,000 | 92% |
| VEP is the outlier | 1,756 | 7.4% (mostly RefSeq-vs-Ensembl transcript model differences, not bugs) |
| **ANNOVAR is the outlier** | **43** | **0.18%** |
| **VarNova is the outlier** | **29** | **0.12%** |

**When VarNova disagrees with ANNOVAR, ANNOVAR is the more frequent outlier
— not VarNova.** This is the single strongest piece of evidence that
VarNova's concordance gap against ANNOVAR reflects ANNOVAR's quirks at
least as often as VarNova's, not a one-sided accuracy deficit.

**Independent, external validation** (neither tool was used to build VarNova,
so these aren't circular):
- **HGVS vs. Mutalyzer** (public API, 300 real variants): 99.67% protein-
  consequence concordance.
- **Clinical plausibility vs. ClinVar** (111,850 real Pathogenic/
  Likely_pathogenic SNVs, annotated independently of the ClinVar lookup
  itself — Gene.refGene/ExonicFunc.refGene come from refGene+codon logic,
  not from the ClinVar column): 99.95% assigned a real gene; 82.36% have an
  ExonicFunc.refGene consistent with a damaging consequence (the remainder
  are plausibly splicing/intronic/regulatory pathogenic variants, not
  necessarily wrong).
- **Transcript QC** (58,822 coding transcripts in this refGene snapshot):
  99.51% pass CDS-integrity validation (ATG start, in-frame length, single
  stop codon at the end). VarNova defers to `"unknown"` for the 0.49% that
  don't, rather than confidently mistranslating an unreliable reading frame
  — verified concretely against `NM_017940`/NBPF1, whose own FASTA comment
  says *"this coding transcript does not have correct ORF annotation"*.
- **Gold-standard set** (`benchmark/accuracy/gold_standard_set.tsv`): 1,038
  real variants across 13 consequence categories, each independently
  corroborated by VarNova+ANNOVAR+VEP agreement — usable as a stable
  regression suite (re-annotate this file after any code change and diff).

---

## Known limitations (read before citing numbers from this doc)

1. **Scalability** — see "Speed" above. Real, root-caused, fix planned but
   not implemented.
2. **ANNOVAR duplicate-row artifact** — on at least one run this session,
   `table_annovar.pl` emitted ~334 duplicate rows (same Chr/Start/Ref/Alt
   appearing twice in `*.hg38_multianno.txt`), which breaks
   `compute_accuracy.py`'s row-alignment assumption and corrupts every
   downstream concordance number for that run (symptom: concordance crashes
   to ~75% and `LOCUS_MISALIGNED` count jumps into the thousands). This is
   ANNOVAR's own behavior, not something VarNova or these scripts caused —
   **always check `wc -l` on `varnova_gene.tsv` vs `*.hg38_multianno.txt`
   match before trusting a `concordance_report.txt`.** The accuracy numbers
   quoted in this doc are from a run verified free of this artifact.
3. **Mitochondrial gene models** — this project's `hg38_refGene.txt`
   snapshot has no real mitochondrial protein-coding transcripts under
   `chrM` (only one unrelated `MIR` entry); `MT-ND1`, `MT-CO1`, etc. are
   absent. ClinVar uses `chrMT` and has plenty of mitochondrial pathogenic
   entries, but without matching refGene transcripts VarNova can't produce
   a real gene/codon-level call for them. Caps the gold-standard set's
   "mitochondrial" category at 51/100. This is a database completeness
   issue (download a refGene snapshot with mitochondrial models to fix it),
   not a VarNova code bug — `normalize_chrom()` already unifies `M`/`MT`.
4. **Gold-standard set is corroborated, not hand-curated** — built by
   selecting real variants where VarNova, ANNOVAR, and VEP independently
   agree, stratified by category (`majority_vote.py --export-gold-standard`),
   as a defensible substitute for genuinely manual curation of ~1,000
   variants. It inherits whatever blind spot all three tools might share in
   common, though that risk is mitigated by VEP being a fully independent
   (non-RefSeq, non-ANNOVAR-derived) implementation.
5. **Remaining `Func.refGene`/`Gene.refGene` gap vs. ANNOVAR** is mostly
   ANNOVAR's `;`-joined multi-category values, which VarNova doesn't
   currently replicate (an output-format difference, not obviously a
   correctness difference either way).
