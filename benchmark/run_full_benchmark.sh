#!/usr/bin/env bash
# =============================================================================
# VarNova v0.3.0 — Full Benchmark Suite
# Speed (100M variants) + Accuracy (ClinVar gold HGVS concordance)
#
# Usage:
#   bash benchmark/run_full_benchmark.sh            # full 100M run
#   bash benchmark/run_full_benchmark.sh --quick    # 1M run for sanity check
#
# Outputs are written to benchmark/results/full_YYYYMMDD_HHMMSS/
#   speed_summary.tsv       — wall time / CPU / RAM / var_per_sec per tool
#   accuracy_report.txt     — HGVS concordance against ClinVar gold
#   <tool>_*.log            — raw stdout/stderr from each tool run
#
# Tools required (checked at start):
#   VarNova     : ./target/release/varnova   (this repo)
#   ANNOVAR     : /media/drprabudh/m1/annovar2025/annovar/table_annovar.pl
#   VEP v111    : conda run -n vep vep
#   SnpEff v5.2 : conda run -n snpeff java -jar <snpEff.jar>
# =============================================================================

set -uo pipefail

# ── Configuration ─────────────────────────────────────────────────────────────

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DB="/media/drprabudh/m1/annovar2025/annovar/humandb"
ANNOVAR_DIR="/media/drprabudh/m1/annovar2025/annovar"
SNPEFF_JAR="/home/drprabudh/anaconda3/envs/snpeff/share/snpeff-5.2-3/snpEff.jar"
VEP_CACHE="/media/drprabudh/m1/vep_cache"
THREADS=48

VCF_100M="$REPO_ROOT/testVCF/cohort_scale/cohort_100000000.vcf"
VCF_1M="$REPO_ROOT/testVCF/cohort_scale/cohort_1000000.vcf"
CLINVAR_VCF="$REPO_ROOT/testVCF/clinvar_gold/clinvar_gold.vcf"
CLINVAR_TRUTH="$REPO_ROOT/testVCF/clinvar_gold/clinvar_gold_truth.tsv"

VARNOVA="$REPO_ROOT/target/release/varnova"
GNOMAD_VCF="$HOME/varnova_db/gnomad_af_only.hg38.vcf.gz"

RUN_TAG="$(date +%Y%m%d_%H%M%S)"
OUT_DIR="$REPO_ROOT/benchmark/results/full_$RUN_TAG"
mkdir -p "$OUT_DIR"

# Quick mode: only 1M variants
QUICK=0
[[ "${1:-}" == "--quick" ]] && QUICK=1

INPUT_VCF="$VCF_100M"
LABEL="100M"
[[ $QUICK -eq 1 ]] && INPUT_VCF="$VCF_1M" && LABEL="1M"

# ── Helpers ───────────────────────────────────────────────────────────────────

log() { echo "[$(date '+%H:%M:%S')] $*"; }

# Run a command, capture wall time / peak RSS, write to speed_summary.tsv
SPEED_TSV="$OUT_DIR/speed_summary.tsv"
echo -e "Tool\tVariants\tWall_sec\tCPU_sec\tPeakRAM_MB\tVar_per_sec" > "$SPEED_TSV"

timed_run() {
    local tool="$1"; local variants="$2"; shift 2
    local log_file="$OUT_DIR/${tool}.log"
    log "Running: $tool on $variants variants..."

    local start_epoch
    start_epoch=$(date +%s%3N)   # milliseconds

    # /usr/bin/time for peak RSS; output goes to log_file
    /usr/bin/time -v "$@" >"$log_file" 2>&1 || true

    local end_epoch
    end_epoch=$(date +%s%3N)
    local wall_ms=$(( end_epoch - start_epoch ))
    local wall_sec
    wall_sec=$(awk "BEGIN{printf \"%.2f\", $wall_ms/1000}")

    # Parse /usr/bin/time output appended to log
    local cpu_sec peak_ram
    cpu_sec=$(grep -oP '(?<=User time \(seconds\): )\S+' "$log_file" | tail -1 || echo "?")
    peak_ram=$(grep -oP '(?<=Maximum resident set size \(kbytes\): )\S+' "$log_file" | tail -1 || echo "?")
    local peak_mb
    peak_mb=$(awk "BEGIN{printf \"%.0f\", ${peak_ram:-0}/1024}" 2>/dev/null || echo "?")

    local vps
    vps=$(awk "BEGIN{printf \"%.0f\", ${variants}/(${wall_ms}/1000)}" 2>/dev/null || echo "?")

    echo -e "${tool}\t${variants}\t${wall_sec}\t${cpu_sec}\t${peak_mb}\t${vps}" >> "$SPEED_TSV"
    log "  Done: ${tool}  wall=${wall_sec}s  RAM=${peak_mb}MB  var/s=${vps}"
}

count_vcf_variants() {
    grep -cv "^#" "$1" 2>/dev/null || echo "?"
}

# ── Prerequisites check ───────────────────────────────────────────────────────

log "=== VarNova v0.3.0 Full Benchmark ==="
log "Mode: $LABEL | Threads: $THREADS | Output: $OUT_DIR"

[[ -f "$VARNOVA" ]] || { log "ERROR: $VARNOVA not found — run 'cargo build --release' first"; exit 1; }
[[ -f "$INPUT_VCF" ]] || { log "ERROR: $INPUT_VCF not found"; exit 1; }
[[ -f "$CLINVAR_VCF" ]] || { log "ERROR: $CLINVAR_VCF not found"; exit 1; }
[[ -f "$CLINVAR_TRUTH" ]] || { log "ERROR: $CLINVAR_TRUTH not found"; exit 1; }

N_VARIANTS=$(count_vcf_variants "$INPUT_VCF")
log "Input variants: $N_VARIANTS"

# =============================================================================
# SPEED BENCHMARK
# =============================================================================

log ""
log "══════════════════════════════════════════════"
log " SPEED BENCHMARK — Gene annotation mode"
log " (fastest comparable mode across all tools)"
log "══════════════════════════════════════════════"

# ── VarNova ───────────────────────────────────────────────────────────────────
log "--- VarNova ---"
timed_run "VarNova_gene" "$N_VARIANTS" \
    "$VARNOVA" table \
        -i "$INPUT_VCF" \
        --gene-db "$DB/hg38_refGene.txt" \
        -t "$THREADS" \
        -o "$OUT_DIR/varnova_gene.tsv"

# ── ANNOVAR ───────────────────────────────────────────────────────────────────
log "--- ANNOVAR ---"
log "  Converting VCF → avinput..."
perl "$ANNOVAR_DIR/convert2annovar.pl" \
    -format vcf4 "$INPUT_VCF" \
    -outfile "$OUT_DIR/annovar_input.avinput" \
    -includeinfo 2>"$OUT_DIR/annovar_convert.log" || true

timed_run "ANNOVAR_gene" "$N_VARIANTS" \
    perl "$ANNOVAR_DIR/annotate_variation.pl" \
        -geneanno -buildver hg38 -dbtype refGene \
        -outfile "$OUT_DIR/annovar_gene" \
        "$OUT_DIR/annovar_input.avinput" "$DB"

# ── VEP ───────────────────────────────────────────────────────────────────────
log "--- Ensembl VEP ---"
rm -f "$OUT_DIR/vep_gene.vcf"
timed_run "VEP_gene" "$N_VARIANTS" \
    conda run -n vep vep \
        --input_file  "$INPUT_VCF" \
        --output_file "$OUT_DIR/vep_gene.vcf" \
        --format vcf --vcf --offline \
        --fork "$THREADS" \
        --cache --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 \
        --no_stats --force_overwrite

# ── SnpEff ────────────────────────────────────────────────────────────────────
log "--- SnpEff ---"
timed_run "SnpEff_gene" "$N_VARIANTS" \
    conda run -n snpeff \
        java -Xmx32g -jar "$SNPEFF_JAR" \
        ann -v GRCh38.99 -noStats \
        -noLog -noDownload \
        "$INPUT_VCF"

# ── Thread-scaling for VarNova (manuscript Figure 2) ─────────────────────────
if [[ $QUICK -eq 0 ]]; then
    log ""
    log "--- VarNova thread scaling (1M input) ---"
    SCALE_TSV="$OUT_DIR/varnova_thread_scaling.tsv"
    echo -e "Threads\tWall_sec\tVar_per_sec\tSpeedup" > "$SCALE_TSV"

    T1_WALL=""
    for T in 1 2 4 8 16 24 48; do
        local_log="$OUT_DIR/varnova_scale_t${T}.log"
        start_ms=$(date +%s%3N)
        /usr/bin/time -v \
            "$VARNOVA" table \
                -i "$VCF_1M" \
                --gene-db "$DB/hg38_refGene.txt" \
                -t "$T" \
                -o /dev/null \
            >"$local_log" 2>&1 || true
        end_ms=$(date +%s%3N)
        wall_ms=$(( end_ms - start_ms ))
        wall_sec=$(awk "BEGIN{printf \"%.2f\", $wall_ms/1000}")
        vps=$(awk "BEGIN{printf \"%.0f\", 1000000/($wall_ms/1000)}")
        [[ -z "$T1_WALL" ]] && T1_WALL="$wall_sec"
        speedup=$(awk "BEGIN{printf \"%.2f\", $T1_WALL/$wall_sec}")
        echo -e "${T}\t${wall_sec}\t${vps}\t${speedup}" >> "$SCALE_TSV"
        log "  t=$T: ${wall_sec}s  ${vps} var/s  ${speedup}×"
    done
fi

# =============================================================================
# ACCURACY — ClinVar gold HGVS concordance
# =============================================================================

log ""
log "══════════════════════════════════════════════"
log " ACCURACY — ClinVar gold-standard HGVS concordance"
log " (95,599 high-confidence P/LP variants)"
log "══════════════════════════════════════════════"

# VarNova on ClinVar gold
VN_CLINVAR="$OUT_DIR/varnova_clinvar.tsv"
log "Running VarNova on ClinVar gold VCF..."
"$VARNOVA" table \
    -i "$CLINVAR_VCF" \
    --gene-db "$DB/hg38_refGene.txt" \
    --filter-db "$GNOMAD_VCF" \
    -t "$THREADS" \
    -o "$VN_CLINVAR" 2>"$OUT_DIR/varnova_clinvar.log"

# ANNOVAR on ClinVar gold (needed as reference for compute_accuracy.py)
AN_CLINVAR_AVINPUT="$OUT_DIR/annovar_clinvar.avinput"
AN_CLINVAR_OUT="$OUT_DIR/annovar_clinvar"
log "Converting ClinVar VCF → avinput..."
perl "$ANNOVAR_DIR/convert2annovar.pl" \
    -format vcf4 "$CLINVAR_VCF" \
    -outfile "$AN_CLINVAR_AVINPUT" \
    -includeinfo 2>/dev/null || true

log "Running ANNOVAR on ClinVar gold VCF..."
perl "$ANNOVAR_DIR/table_annovar.pl" \
    "$AN_CLINVAR_AVINPUT.avinput" "$DB" \
    -buildver hg38 \
    -out "$AN_CLINVAR_OUT" \
    -remove \
    -protocol refGene \
    -operation g \
    -nastring . \
    -csvout 2>"$OUT_DIR/annovar_clinvar.log" || true

# Find the ANNOVAR output file
AN_CLINVAR_TSV=$(ls "${AN_CLINVAR_OUT}".hg38_multianno.* 2>/dev/null | head -1 || echo "")

# Run accuracy comparison
log "Computing HGVS concordance..."
if [[ -f "$AN_CLINVAR_TSV" ]]; then
    python3 "$REPO_ROOT/benchmark/accuracy/compute_accuracy.py" \
        --varnova "$VN_CLINVAR" \
        --annovar "$AN_CLINVAR_TSV" \
        --clinvar-gold "$CLINVAR_TRUTH" \
        --out-dir "$OUT_DIR" \
        2>&1 | tee "$OUT_DIR/accuracy_report.txt"
else
    log "ANNOVAR ClinVar output not found — running VarNova-only accuracy..."
    python3 -c "
import sys
sys.path.insert(0, '$REPO_ROOT/benchmark/accuracy')
from compute_accuracy import load_tsv, compare_clinvar_gold
rows = load_tsv('$VN_CLINVAR')
report = []
compare_clinvar_gold(rows, '$CLINVAR_TRUTH', report)
text = '\n'.join(report)
print(text)
open('$OUT_DIR/accuracy_report.txt', 'w').write(text + '\n')
"
fi

# =============================================================================
# SUMMARY REPORT
# =============================================================================

log ""
log "══════════════════════════════════════════════"
log " RESULTS SUMMARY"
log "══════════════════════════════════════════════"
log ""
log "Speed (${LABEL} variants, ${THREADS} threads):"
column -t -s $'\t' "$SPEED_TSV"
log ""
log "Accuracy (ClinVar gold 95,599 P/LP):"
grep -E "accuracy|selection|Matched" "$OUT_DIR/accuracy_report.txt" 2>/dev/null || true
log ""
log "All outputs: $OUT_DIR"
log "Speed TSV:   $SPEED_TSV"
log "Accuracy:    $OUT_DIR/accuracy_report.txt"
[[ -f "$OUT_DIR/varnova_thread_scaling.tsv" ]] && \
    log "Scaling:     $OUT_DIR/varnova_thread_scaling.tsv"
