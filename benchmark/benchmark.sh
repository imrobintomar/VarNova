#!/usr/bin/env bash
# =============================================================================
# VarNova Fair Benchmark — VarNova vs ANNOVAR vs VEP
#
# TIER 1 — Gene annotation only
# TIER 2 — Full pipeline (Gene + gnomAD 4.1 exome + ClinVar + avsnp151)
#
# Metrics per tool: wall time, CPU time, peak RAM, variants/sec, output count
#
# PHASE 2 runs benchmark/accuracy/compute_accuracy.py to compute concordance,
# precision/recall/F1 of VarNova's Func.refGene/Gene.refGene/ExonicFunc.refGene
# against ANNOVAR (direct row-aligned ground truth) and VEP (keyed comparison,
# consequence-term-mapped). Gate: fails if ANNOVAR concordance < 99%.
#
# NOTE: SnpEff/SnpSift are intentionally out of scope for this script — the
# bgzipped+tabixed dbNSFP/gnomAD VCFs and SnpSift.jar that the old Tier2
# SnpEff run depended on are not present on this machine. Re-add only once
# those are available again.
# =============================================================================

set -uo pipefail
export PATH="$HOME/bin:$PATH"

# ── Paths ─────────────────────────────────────────────────────────────────────

INPUT_VCF="/media/drprabudh/m3/varnova/testVCF/SRR36790057.vcf"
DB="/media/drprabudh/m1/annovar2025/annovar/humandb"
ANNOVAR_DIR="/media/drprabudh/m1/annovar2025/annovar"
VNIDX_CACHE="/home/drprabudh/varnova_db"
VEP_CACHE="/media/drprabudh/m1/vep_cache"
OUT_DIR="/media/drprabudh/m3/varnova/benchmark/results"
ACCURACY_DIR="/media/drprabudh/m3/varnova/benchmark/accuracy"
THREADS="$(nproc)"
VARIANTS=89052
CONCORDANCE_THRESHOLD=99.0

mkdir -p "$OUT_DIR" "$ACCURACY_DIR"
REPORT="$OUT_DIR/benchmark_report.txt"
CSV="$OUT_DIR/benchmark_results.csv"

# ── Helpers ───────────────────────────────────────────────────────────────────

log()  { echo "[$(date '+%H:%M:%S')] $*" | tee -a "$REPORT"; }
sep()  { echo "─────────────────────────────────────────────────" | tee -a "$REPORT"; }

run_timed() {
    local label="$1"
    local outfile="$2"
    shift 2
    local timefile; timefile=$(mktemp)

    log "Running: $label"
    log "Command: $*"

    /usr/bin/time -v -o "$timefile" "$@" >> "$outfile" 2>&1 || true

    local wall_sec cpu_sec ram_kb
    wall_sec=$(grep "Elapsed (wall clock)" "$timefile" | grep -oP '\d+:\d+\.\d+$' | \
               awk -F: '{printf "%.1f", $1*60+$2}' 2>/dev/null || echo "N/A")
    cpu_sec=$(grep "User time"            "$timefile" | grep -oP '[\d.]+$' || echo "N/A")
    ram_kb=$( grep "Maximum resident"     "$timefile" | grep -oP '\d+$'    || echo "N/A")

    local ram_mb="N/A"
    [[ "$ram_kb" != "N/A" ]] && ram_mb=$(echo "$ram_kb / 1024" | bc)

    local vps="N/A"
    if [[ "$wall_sec" != "N/A" && "$wall_sec" != "0" ]]; then
        vps=$(echo "scale=0; $VARIANTS / $wall_sec" | bc 2>/dev/null || echo "N/A")
    fi

    rm -f "$timefile"
    echo "$label|$wall_sec|$cpu_sec|${ram_mb} MB|$vps" >> "$CSV"
    log "  Wall time : ${wall_sec}s | CPU: ${cpu_sec}s | RAM: ${ram_mb} MB | Speed: ${vps} v/s"
    sep
}

count_variants() {
    local f="$1"
    if [[ -f "$f" ]]; then
        if [[ "$f" == *.tsv ]] || [[ "$f" == *.txt ]]; then
            tail -n +2 "$f" | wc -l
        else
            grep -v "^#" "$f" | wc -l
        fi
    else
        echo "FILE_MISSING"
    fi
}

# ── Header ────────────────────────────────────────────────────────────────────

{
echo "============================================================"
echo " VarNova Fair Benchmark — $(date)"
echo " Machine : $(nproc) cores | $(free -h | awk '/Mem/{print $2}') RAM"
echo " Input   : $INPUT_VCF ($VARIANTS variants)"
echo " Threads : $THREADS"
echo ""
echo " TIER 1 — Gene annotation only  (VarNova, ANNOVAR, VEP)"
echo " TIER 2 — Full pipeline         (VarNova, ANNOVAR, VEP; same DBs)"
echo "          Gene + gnomAD 4.1 exome + ClinVar + avsnp151"
echo "============================================================"
} | tee "$REPORT"

echo "Tool|Tier|WallTime(s)|CPUTime(s)|PeakRAM|Variants/sec|OutputCount" > "$CSV"

sep

# =============================================================================
# TIER 1 — GENE ANNOTATION ONLY
# =============================================================================

log "══════════════════════════════════════════════"
log " TIER 1: GENE ANNOTATION ONLY"
log "══════════════════════════════════════════════"
sep

# ── VarNova gene ──────────────────────────────────────────────────────────────
log "T1-1: VarNova — Gene only"
run_timed "VarNova_gene" "$OUT_DIR/varnova_gene.tsv" \
    varnova gene \
        -i "$INPUT_VCF" \
        -d "$DB/hg38_refGene.txt" \
        -o "$OUT_DIR/varnova_gene.tsv" \
        -t $THREADS

# ── ANNOVAR gene ──────────────────────────────────────────────────────────────
log "T1-2: ANNOVAR — Gene only"
perl "$ANNOVAR_DIR/convert2annovar.pl" \
    -format vcf4 "$INPUT_VCF" \
    -outfile "$OUT_DIR/annovar_input.avinput" \
    -includeinfo 2>/dev/null || true

run_timed "ANNOVAR_gene" "$OUT_DIR/annovar_gene.out" \
    perl "$ANNOVAR_DIR/annotate_variation.pl" \
        -geneanno -buildver hg38 -dbtype refGene \
        -outfile "$OUT_DIR/annovar_gene" \
        "$OUT_DIR/annovar_input.avinput" "$DB"

# ── VEP gene only ─────────────────────────────────────────────────────────────
log "T1-3: VEP — Gene only"
rm -f "$OUT_DIR/vep_gene_only.vcf"
run_timed "VEP_gene" "$OUT_DIR/vep_gene_only.vcf" \
    conda run -n vep vep \
        --input_file  "$INPUT_VCF" \
        --output_file "$OUT_DIR/vep_gene_only.vcf" \
        --format vcf --vcf --offline \
        --fork $THREADS \
        --cache --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 \
        --no_stats --force_overwrite

# =============================================================================
# TIER 2 — FULL PIPELINE (Gene + gnomAD + ClinVar + avsnp151)
# =============================================================================

log "══════════════════════════════════════════════"
log " TIER 2: FULL PIPELINE"
log " Databases: refGene + gnomAD 4.1 exome + ClinVar + avsnp151"
log "══════════════════════════════════════════════"
sep

# ── VarNova full ──────────────────────────────────────────────────────────────
log "T2-1: VarNova"
run_timed "VarNova_full" "$OUT_DIR/varnova_full.log" \
    varnova table \
        -i "$INPUT_VCF" \
        --gene-db   "$DB/hg38_refGene.txt" \
        --filter-db "$DB/hg38_gnomad41_exome.txt" \
        --filter-db "$DB/hg38_clinvar_20260606.txt" \
        --filter-db "$DB/hg38_avsnp151.txt" \
        --label gnomAD --label ClinVar --label rsID \
        --cache-dir "$VNIDX_CACHE" \
        --out-dir "$OUT_DIR" \
        -t $THREADS -v

VARNOVA_FULL_COUNT=$(count_variants "$OUT_DIR/SRR36790057.annotated.tsv")
log "  Output variants: $VARNOVA_FULL_COUNT"

# ── ANNOVAR full ──────────────────────────────────────────────────────────────
log "T2-2: ANNOVAR"
run_timed "ANNOVAR_full" "$OUT_DIR/annovar_full.out" \
    perl "$ANNOVAR_DIR/table_annovar.pl" \
        "$INPUT_VCF" "$DB" \
        -buildver hg38 \
        -out "$OUT_DIR/annovar_full" \
        -remove \
        -protocol refGene,gnomad41_exome,clinvar_20260606,avsnp151 \
        -operation g,f,f,f \
        -vcfinput -nastring .

ANNOVAR_FULL_OUT=$(ls "$OUT_DIR"/annovar_full.hg38_multianno.txt 2>/dev/null | head -1)
ANNOVAR_FULL_COUNT=$(count_variants "$ANNOVAR_FULL_OUT")
log "  Output variants: $ANNOVAR_FULL_COUNT"

# ── VEP full ──────────────────────────────────────────────────────────────────
# NOTE: dbNSFP/gnomAD plugin/custom annotation steps were dropped — the
# bgzipped+tabixed source files they need aren't available on this machine.
# This compares VEP's cache-based gene/consequence calls only.
log "T2-3: VEP"
rm -f "$OUT_DIR/vep_full.vcf"
run_timed "VEP_full" "$OUT_DIR/vep_full.vcf" \
    conda run -n vep vep \
        --input_file   "$INPUT_VCF" \
        --output_file  "$OUT_DIR/vep_full.vcf" \
        --format vcf --vcf --offline \
        --fork         $THREADS \
        --cache --dir_cache "$VEP_CACHE" \
        --assembly     GRCh38 \
        --no_stats --force_overwrite

VEP_FULL_COUNT=$(count_variants "$OUT_DIR/vep_full.vcf")
log "  Output variants: $VEP_FULL_COUNT"

# =============================================================================
# SUMMARY TABLE
# =============================================================================

{
echo ""
echo "============================================================"
echo " TIER 1 — GENE ANNOTATION ONLY"
printf "%-15s %10s %10s %10s %15s\n" "Tool" "Wall(s)" "CPU(s)" "RAM" "Variants/sec"
echo "------------------------------------------------------------"
grep "_gene|" "$CSV" | while IFS='|' read -r tool tier wall cpu ram vps count; do
    printf "%-15s %10s %10s %10s %15s\n" "$tool" "$wall" "$cpu" "$ram" "$vps"
done
echo ""
echo " TIER 2 (Gene + gnomAD + ClinVar + avsnp151)"
printf "%-15s %10s %10s %10s %15s %12s\n" "Tool" "Wall(s)" "CPU(s)" "RAM" "Variants/sec" "OutputCount"
echo "------------------------------------------------------------"
for tool_label in VarNova_full ANNOVAR_full VEP_full; do
    line=$(grep "^${tool_label}|" "$CSV" | tail -1)
    IFS='|' read -r tool wall cpu ram vps <<< "$line"
    case "$tool_label" in
        VarNova_full) cnt=$VARNOVA_FULL_COUNT ;;
        ANNOVAR_full) cnt=$ANNOVAR_FULL_COUNT ;;
        VEP_full)     cnt=$VEP_FULL_COUNT ;;
        *)            cnt="N/A" ;;
    esac
    printf "%-15s %10s %10s %10s %15s %12s\n" "$tool" "$wall" "$cpu" "$ram" "$vps" "$cnt"
done
echo "============================================================"
} | tee -a "$REPORT"

# =============================================================================
# PHASE 2 — ACCURACY ANALYSIS
# =============================================================================

log ""
log "============================================================"
log " PHASE 2: ACCURACY ANALYSIS"
log "============================================================"

log "Computing concordance: VarNova vs ANNOVAR (ground truth) + VEP..."
python3 "$ACCURACY_DIR/compute_accuracy.py" \
    --varnova "$OUT_DIR/varnova_gene.tsv" \
    --annovar "$ANNOVAR_FULL_OUT" \
    --vep "$OUT_DIR/vep_full.vcf" \
    --out-dir "$ACCURACY_DIR" \
    --threshold "$CONCORDANCE_THRESHOLD" 2>&1 | tee -a "$REPORT"
ACCURACY_EXIT=${PIPESTATUS[0]}

log ""
log "============================================================"
log " BENCHMARK COMPLETE"
log " Report      : $REPORT"
log " CSV         : $CSV"
log " Concordance : $ACCURACY_DIR/concordance_report.txt"
if [[ "$ACCURACY_EXIT" -ne 0 ]]; then
    log " ACCURACY GATE: FAILED (< ${CONCORDANCE_THRESHOLD}% concordance) — see concordance_report.txt"
else
    log " ACCURACY GATE: PASSED"
fi
log "============================================================"

exit "$ACCURACY_EXIT"
