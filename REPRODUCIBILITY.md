# Reproducing VarNova's benchmark and accuracy figures

This document describes how to reproduce the speed and concordance numbers
reported for VarNova, from a clean checkout.

## What's bundled vs. what you need to supply

Bundled in this repo (and the Docker image):
- VarNova source + the compiled CLI
- `benchmark/benchmark.sh` — the speed + concordance benchmark driver
- `benchmark/accuracy/*.py` — concordance, majority-vote triage, and
  transcript QC scripts
- `testVCF/` — sample VCFs used as benchmark input

**Not bundled** (license/size constraints — you must supply your own):
- **ANNOVAR** — requires a free registration-gated download from
  https://annovar.openbioinformatics.org/. Needed for the `ANNOVAR_*` rows
  in the benchmark and as the concordance ground truth.
- **Ensembl VEP** — install via `mamba create -n vep -c bioconda -c conda-forge
  ensembl-vep`, then download a cache with `vep_install` (or
  `conda run -n vep vep_install -a cf -s homo_sapiens -y GRCh38`). Needed for
  the `VEP_*` rows and the 3-tool majority-vote triage.
- **SnpEff** (optional, not currently wired into `benchmark.sh`) — install via
  `mamba create -n snpeff -c bioconda -c conda-forge snpeff`, then
  `conda run -n snpeff snpEff download GRCh38.99`.
- **Reference databases** — `refGene`, `gnomAD`, `ClinVar`, `avsnp151` in
  ANNOVAR `humandb/` format. Download via `varnova download` (see README) or
  ANNOVAR's own `annotate_variation.pl -downdb`.

## Steps

```bash
# 1. Build VarNova
cargo build --release -p varnova
ln -sf "$(pwd)/target/release/varnova" ~/bin/varnova   # put it on PATH

# 2. Edit benchmark/benchmark.sh paths to point at your ANNOVAR install,
#    VEP conda env name, and humandb/ directory (DB, ANNOVAR_DIR, VEP_CACHE
#    near the top of the script).

# 3. Run the full benchmark + concordance gate
bash benchmark/benchmark.sh
# -> benchmark/results/benchmark_report.txt   (speed)
# -> benchmark/results/benchmark_results.csv  (speed, machine-readable)
# -> benchmark/accuracy/concordance_report.txt (Func/Gene/ExonicFunc concordance
#    + precision/recall/F1 against ANNOVAR, plus a VEP comparison)

# 4. 3-tool majority-vote disagreement triage (which tool is the outlier
#    when they disagree — answers "is VarNova correct?" more directly than
#    a 2-tool concordance number can)
python3 benchmark/accuracy/majority_vote.py \
    --varnova benchmark/results/varnova_gene.tsv \
    --annovar benchmark/results/annovar_full.hg38_multianno.txt \
    --vep benchmark/results/vep_full.vcf \
    --out-dir benchmark/accuracy/

# 5. Transcript QC validation (CDS-integrity stats across the refGene
#    database — how many transcripts have a malformed ORF)
python3 benchmark/accuracy/transcript_qc.py \
    --refgene /path/to/humandb/hg38_refGene.txt \
    --mrna /path/to/humandb/hg38_refGeneMrna.fa \
    --out-dir benchmark/accuracy/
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

The image only contains VarNova itself — mount your ANNOVAR/VEP installations
and database directories as volumes if you want to reproduce the full
benchmark comparison inside the container (or run those tools on the host and
only use the container for the VarNova half).

## Expected results (reference run)

Measured on a 48-core / 62 GB RAM machine, `testVCF/SRR36790057.vcf`
(89,052 input variants, 90,188 after multi-allelic expansion), against
refGene + gnomAD 4.1 exome + ClinVar + avsnp151:

| Tool | Tier 1 (gene only) | Tier 2 (full pipeline) |
|---|---|---|
| VarNova | ~99,000 variants/sec | ~2,500 variants/sec |
| ANNOVAR | ~11,000 variants/sec | ~500 variants/sec |
| VEP | ~2,000 variants/sec | ~2,000 variants/sec |

Concordance against ANNOVAR (same run): `ExonicFunc.refGene` 99.66%,
`Gene.refGene` 96.2%, `Func.refGene` 97.4%. See
`benchmark/accuracy/concordance_report.txt` for the full breakdown and known
remaining disagreement categories.

Exact figures will vary by machine, database versions, and VEP cache version
— re-run the steps above for your own environment rather than treating the
numbers above as exact.
