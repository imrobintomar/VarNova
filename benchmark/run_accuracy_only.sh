#!/usr/bin/env bash
# VarNova v0.3.0 — Accuracy benchmark only (ClinVar gold HGVS concordance)
# Usage: bash benchmark/run_accuracy_only.sh
set -uo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DB="/media/drprabudh/m1/annovar2025/annovar/humandb"
ANNOVAR_DIR="/media/drprabudh/m1/annovar2025/annovar"
VARNOVA="$REPO_ROOT/target/release/varnova"
GNOMAD="$HOME/varnova_db/gnomad_af_only.hg38.vcf.gz"
CLINVAR_VCF="$REPO_ROOT/testVCF/clinvar_gold/clinvar_gold.vcf"
TRUTH="$REPO_ROOT/testVCF/clinvar_gold/clinvar_gold_truth.tsv"
OUT="$REPO_ROOT/benchmark/results/accuracy_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$OUT"
T=48

log() { echo "[$(date '+%H:%M:%S')] $*"; }

log "=== VarNova Accuracy Benchmark ==="
log "Output: $OUT"

# 1. VarNova annotation
log "Running VarNova on ClinVar gold (95,599 variants)..."
"$VARNOVA" table \
    -i "$CLINVAR_VCF" \
    --gene-db "$DB/hg38_refGene.txt" \
    --filter-db "$GNOMAD" \
    -t "$T" \
    -o "$OUT/varnova_clinvar.tsv" 2>&1

# 2. ANNOVAR annotation (reference for ANNOVAR vs VarNova concordance)
log "Converting ClinVar VCF for ANNOVAR..."
perl "$ANNOVAR_DIR/convert2annovar.pl" \
    -format vcf4 "$CLINVAR_VCF" \
    -outfile "$OUT/annovar_clinvar_input" \
    -includeinfo 2>/dev/null || true

log "Running ANNOVAR on ClinVar gold..."
perl "$ANNOVAR_DIR/table_annovar.pl" \
    "$OUT/annovar_clinvar_input.avinput" "$DB" \
    -buildver hg38 \
    -out "$OUT/annovar_clinvar" \
    -remove \
    -protocol refGene \
    -operation g \
    -nastring . 2>/dev/null || true

AN_TSV=$(ls "$OUT"/annovar_clinvar.hg38_multianno.txt 2>/dev/null | head -1 || echo "")

# 3. Accuracy report
log "Computing concordance..."
if [[ -f "$AN_TSV" ]]; then
    python3 "$REPO_ROOT/benchmark/accuracy/compute_accuracy.py" \
        --varnova "$OUT/varnova_clinvar.tsv" \
        --annovar "$AN_TSV" \
        --clinvar-gold "$TRUTH" \
        --out-dir "$OUT" \
        2>&1 | tee "$OUT/accuracy_report.txt"
else
    python3 - <<EOF
import sys; sys.path.insert(0, '$REPO_ROOT/benchmark/accuracy')
from compute_accuracy import load_tsv, compare_clinvar_gold
rows = load_tsv('$OUT/varnova_clinvar.tsv')
report = []
compare_clinvar_gold(rows, '$TRUTH', report)
text = '\n'.join(report)
print(text)
open('$OUT/accuracy_report.txt','w').write(text+'\n')
EOF
fi

log ""
log "=== RESULTS ==="
grep -E "accuracy|selection|Matched|Gold" "$OUT/accuracy_report.txt" || true
log "Full report: $OUT/accuracy_report.txt"
