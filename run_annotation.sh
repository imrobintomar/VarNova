#!/usr/bin/env bash
# =============================================================================
# VarNova — Germline Batch Annotation
# DBs loaded ONCE, all 7 samples annotated in sequence
# =============================================================================

set -euo pipefail
export PATH="$HOME/bin:$PATH"

# ── Paths ─────────────────────────────────────────────────────────────────────

VCF_DIR="/media/drprabudh/m3/varnova/testVCF"
OUT_DIR="/media/drprabudh/m3/varnova/results"
DB="/media/drprabudh/m1/annovar/hg38_humandb"
THREADS=48

mkdir -p "$OUT_DIR"

# ── Run — DBs loaded once, all 7 samples annotated ───────────────────────────

echo "Started: $(date)"

varnova table \
    $(for vcf in "$VCF_DIR"/*.vcf; do echo "-i $vcf"; done) \
    --gene-db   "$DB/hg38_refGene.txt"           \
    --filter-db "$DB/hg38_dbnsfp47a.txt"         \
    --filter-db "$DB/hg38_clinvar_20240416.txt"  \
    --filter-db "$DB/hg38_gnomad41_exome.txt"    \
    --filter-db "$DB/hg38_gnomad41_genome.txt"   \
    --filter-db "$DB/hg38_avsnp150.txt"          \
    --filter-db "$DB/hg38_cosmic84_coding.txt"   \
    --filter-db "$DB/hg38_exac03.txt"            \
    --label dbNSFP47a                            \
    --label ClinVar                              \
    --label gnomAD41_exome                       \
    --label gnomAD41_genome                      \
    --label avsnp150                             \
    --label COSMIC84                             \
    --label ExAC03                               \
    --out-dir "$OUT_DIR"                         \
    -t $THREADS                                  \
    -v

echo "Finished: $(date)"
echo ""
echo "Output files:"
ls -lh "$OUT_DIR"/*.annotated.tsv
