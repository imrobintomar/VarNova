#!/usr/bin/env bash
# =============================================================================
# VarNova Benchmark Suite
# Compares: VarNova vs ANNOVAR vs VEP vs SnpEff (if installed)
# Metric: Wall time, CPU time, Peak RAM, Variants/second
# Input:  Single VCF (SRR36790057.vcf, 89,052 variants)
# =============================================================================

set -euo pipefail
export PATH="$HOME/bin:$PATH"

# ── Config ────────────────────────────────────────────────────────────────────

INPUT_VCF="/media/drprabudh/m3/varnova/testVCF/SRR36790057.vcf"
DB="/media/drprabudh/m1/annovar/hg38_humandb"
ANNOVAR_DIR="/media/drprabudh/m1/annovar"
SNPEFF_JAR="/media/drprabudh/m1/annovar/snpEff/snpEff.jar"
OUT_DIR="/media/drprabudh/m3/varnova/benchmark/results"
THREADS=48
VARIANTS=89052

mkdir -p "$OUT_DIR"
REPORT="$OUT_DIR/benchmark_report.txt"
CSV="$OUT_DIR/benchmark_results.csv"

# ── Helpers ───────────────────────────────────────────────────────────────────

log()  { echo "[$(date '+%H:%M:%S')] $*" | tee -a "$REPORT"; }
sep()  { echo "─────────────────────────────────────────────────" | tee -a "$REPORT"; }

# Run a command, capture wall time + peak RAM, return results
# Usage: run_timed <label> <output_file> <command...>
run_timed() {
    local label="$1"
    local outfile="$2"
    shift 2

    local timefile
    timefile=$(mktemp)

    log "Running: $label"
    log "Command: $*"

    /usr/bin/time -v -o "$timefile" "$@" >> "$outfile" 2>&1 || true

    # parse GNU time output
    local wall_sec cpu_sec ram_kb
    wall_sec=$(grep "Elapsed (wall clock)" "$timefile" | grep -oP '\d+:\d+\.\d+$' | \
               awk -F: '{printf "%.1f", $1*60+$2}' 2>/dev/null || echo "N/A")
    cpu_sec=$(grep "User time"  "$timefile" | grep -oP '[\d.]+$' || echo "N/A")
    ram_kb=$( grep "Maximum resident" "$timefile" | grep -oP '\d+$' || echo "N/A")

    local ram_mb="N/A"
    [[ "$ram_kb" != "N/A" ]] && ram_mb=$(echo "$ram_kb / 1024" | bc)

    local vps="N/A"
    if [[ "$wall_sec" != "N/A" && "$wall_sec" != "0" ]]; then
        vps=$(echo "scale=0; $VARIANTS / $wall_sec" | bc 2>/dev/null || echo "N/A")
    fi

    rm -f "$timefile"

    # store results
    echo "$label|$wall_sec|$cpu_sec|${ram_mb} MB|$vps" >> "$CSV"

    log "  Wall time : ${wall_sec}s"
    log "  CPU time  : ${cpu_sec}s"
    log "  Peak RAM  : ${ram_mb} MB"
    log "  Speed     : ${vps} variants/sec"
    sep
}

# ── Accuracy dirs ─────────────────────────────────────────────────────────────

ACCURACY_DIR="/media/drprabudh/m3/varnova/benchmark/accuracy"
mkdir -p "$ACCURACY_DIR"

# ── Header ────────────────────────────────────────────────────────────────────

{
echo "============================================================"
echo " VarNova Benchmark Suite"
echo " Date    : $(date)"
echo " Machine : $(nproc) cores | $(free -h | awk '/Mem/{print $2}') RAM"
echo " HDD     : $(df -h /media/drprabudh/m1 | awk 'NR==2{print $2}') total"
echo " Input   : $INPUT_VCF"
echo " Variants: $VARIANTS"
echo " Threads : $THREADS"
echo "============================================================"
} | tee "$REPORT"

echo "Tool|WallTime(s)|CPUTime(s)|PeakRAM|Variants/sec" > "$CSV"

sep

# ═══════════════════════════════════════════════════════════════
# TOOL 1 — VarNova (Rust) — Gene only
# ═══════════════════════════════════════════════════════════════

log "TOOL 1: VarNova — Gene annotation only"
run_timed "VarNova_gene" "$OUT_DIR/varnova_gene.tsv" \
    varnova gene \
        -i "$INPUT_VCF" \
        -d "$DB/hg38_refGene.txt" \
        -o "$OUT_DIR/varnova_gene.tsv" \
        -t $THREADS

# ═══════════════════════════════════════════════════════════════
# TOOL 2 — VarNova (Rust) — Full pipeline (gene + 3 DBs)
# ═══════════════════════════════════════════════════════════════

log "TOOL 2: VarNova — Full pipeline (gene + gnomAD + ClinVar + avsnp)"
run_timed "VarNova_full" "$OUT_DIR/varnova_full.tsv" \
    varnova table \
        -i "$INPUT_VCF" \
        --gene-db   "$DB/hg38_refGene.txt" \
        --filter-db "$DB/hg38_gnomad41_exome.txt" \
        --filter-db "$DB/hg38_clinvar_20240416.txt" \
        --filter-db "$DB/hg38_avsnp150.txt" \
        --label gnomAD --label ClinVar --label rsID \
        --out-dir "$OUT_DIR" \
        -t $THREADS

# ═══════════════════════════════════════════════════════════════
# TOOL 3 — ANNOVAR (Perl) — Gene only
# ═══════════════════════════════════════════════════════════════

log "TOOL 3: ANNOVAR — Gene annotation only"

# convert VCF to ANNOVAR format first
perl "$ANNOVAR_DIR/convert2annovar.pl" \
    -format vcf4 "$INPUT_VCF" \
    -outfile "$OUT_DIR/annovar_input.avinput" \
    -includeinfo 2>/dev/null || true

run_timed "ANNOVAR_gene" "$OUT_DIR/annovar_gene.out" \
    perl "$ANNOVAR_DIR/annotate_variation.pl" \
        -geneanno \
        -buildver hg38 \
        -dbtype refGene \
        -outfile "$OUT_DIR/annovar_gene" \
        "$OUT_DIR/annovar_input.avinput" \
        "$DB"

# ═══════════════════════════════════════════════════════════════
# TOOL 4 — ANNOVAR (Perl) — Full pipeline (gene + gnomAD + ClinVar + avsnp)
# ═══════════════════════════════════════════════════════════════

log "TOOL 4: ANNOVAR — Full pipeline (gene + gnomAD + ClinVar + avsnp)"
run_timed "ANNOVAR_full" "$OUT_DIR/annovar_full.out" \
    perl "$ANNOVAR_DIR/table_annovar.pl" \
        "$INPUT_VCF" \
        "$DB" \
        -buildver hg38 \
        -out "$OUT_DIR/annovar_full" \
        -remove \
        -protocol refGene,gnomad41_exome,clinvar_20240416,avsnp150 \
        -operation g,f,f,f \
        -vcfinput \
        -nastring .

# ═══════════════════════════════════════════════════════════════
# TOOL 5 — VEP (if installed)
# ═══════════════════════════════════════════════════════════════

VEP_CACHE="/media/drprabudh/m1/vep_cache"
VEP_CMD="conda run -n vep vep"

VEP_PLUGIN_DIR="/home/drprabudh/miniconda3/envs/vep/share/ensembl-vep-115.2-1"
DBNSFP_COMBINED="/media/drprabudh/m1/annovar/dbNSFP4.7a/dbNSFP4.7a_combined.gz"
GNOMAD_BGZ="/media/drprabudh/m1/annovar/gnomad_vcf/gnomad.exome.v4.1.vcf.bgz"
CLINVAR_BGZ="/media/drprabudh/m1/vep_cache/clinvar.vcf.bgz"

if conda run -n vep vep --help &>/dev/null && [[ -d "$VEP_CACHE/homo_sapiens" ]]; then

    # ── build plugin args if data files exist ─────────────────────────────────
    PLUGIN_ARGS=()

    # dbNSFP plugin
    if [[ -f "$DBNSFP_COMBINED" && -f "${DBNSFP_COMBINED}.tbi" ]]; then
        log "  VEP: dbNSFP plugin enabled"
        PLUGIN_ARGS+=(
            "--plugin" "dbNSFP,${DBNSFP_COMBINED},SIFT_score,Polyphen2_HDIV_score,CADD_phred,REVEL_score,gnomAD_genomes_AF"
        )
    else
        log "  VEP: dbNSFP not indexed — run prepare_vep_data.sh to enable"
    fi

    # gnomAD custom annotation (chr1 available)
    if [[ -f "$GNOMAD_BGZ" && -f "${GNOMAD_BGZ}.tbi" ]]; then
        log "  VEP: gnomAD custom annotation enabled (chr1-4)"
        PLUGIN_ARGS+=(
            "--custom" "${GNOMAD_BGZ},gnomAD_exome,vcf,exact,0,AF,AF_afr,AF_amr,AF_eas,AF_nfe,AF_sas,AF_grpmax"
        )
    fi

    # ClinVar custom annotation
    if [[ -f "$CLINVAR_BGZ" && -f "${CLINVAR_BGZ}.tbi" ]]; then
        log "  VEP: ClinVar custom annotation enabled"
        PLUGIN_ARGS+=(
            "--custom" "${CLINVAR_BGZ},ClinVar,vcf,exact,0,CLNSIG,CLNDN"
        )
    fi

    log "TOOL 5: VEP 115.2 — Gene + ${#PLUGIN_ARGS[@]} plugin args (hg38, $THREADS forks)"

    # remove old output so VEP doesn't refuse to overwrite
    rm -f "$OUT_DIR/vep_out.vcf"

    run_timed "VEP_gene" "$OUT_DIR/vep_out.vcf" \
        conda run -n vep vep \
            --input_file   "$INPUT_VCF" \
            --output_file  "$OUT_DIR/vep_out.vcf" \
            --format vcf   \
            --vcf          \
            --offline      \
            --fork         $THREADS \
            --cache        \
            --dir_cache    "$VEP_CACHE" \
            --dir_plugins  "$VEP_PLUGIN_DIR" \
            --assembly     GRCh38 \
            --no_stats     \
            --force_overwrite \
            "${PLUGIN_ARGS[@]}"

elif conda run -n vep vep --help &>/dev/null; then
    log "TOOL 5: VEP installed but cache missing at $VEP_CACHE"
    echo "VEP|CACHE_MISSING|N/A|N/A|N/A" >> "$CSV"
    sep
else
    log "TOOL 5: VEP — NOT INSTALLED"
    echo "VEP|NOT_INSTALLED|N/A|N/A|N/A" >> "$CSV"
    sep
fi

# ═══════════════════════════════════════════════════════════════
# TOOL 6 — SnpEff (if installed)
# ═══════════════════════════════════════════════════════════════

if [[ -f "$SNPEFF_JAR" ]]; then
    log "TOOL 6: SnpEff 5.2a — Gene annotation (hg38)"
    run_timed "SnpEff_gene" "$OUT_DIR/snpeff_out.vcf" \
        java -Xmx16g \
            -jar "$SNPEFF_JAR" \
            ann \
            -v hg38 \
            -noStats \
            "$INPUT_VCF"
else
    log "TOOL 6: SnpEff — NOT FOUND at $SNPEFF_JAR (skipping)"
    echo "SnpEff|NOT_INSTALLED|N/A|N/A|N/A" >> "$CSV"
    sep
fi

# ═══════════════════════════════════════════════════════════════
# FINAL REPORT
# ═══════════════════════════════════════════════════════════════

{
echo ""
echo "============================================================"
echo " BENCHMARK RESULTS SUMMARY"
echo " Input: $VARIANTS variants | Threads: $THREADS | HDD: 82 MB/s"
echo "============================================================"
printf "%-20s %12s %10s %12s %15s\n" \
       "Tool" "Wall(sec)" "CPU(sec)" "Peak RAM" "Variants/sec"
echo "------------------------------------------------------------"

tail -n +2 "$CSV" | while IFS='|' read -r tool wall cpu ram vps; do
    printf "%-20s %12s %10s %12s %15s\n" "$tool" "$wall" "$cpu" "$ram" "$vps"
done

echo "============================================================"
echo " Full log : $REPORT"
echo " CSV data : $CSV"
echo "============================================================"
} | tee -a "$REPORT"

# ═══════════════════════════════════════════════════════════════
# PHASE 2 — ACCURACY ANALYSIS
# ═══════════════════════════════════════════════════════════════

log ""
log "============================================================"
log " PHASE 2: ACCURACY ANALYSIS"
log "============================================================"

log "Step 1: Building gold standard from ClinVar..."
python3 "$ACCURACY_DIR/build_goldstandard.py" 2>&1 | tee -a "$REPORT"

log "Step 2: Computing accuracy metrics and generating plots..."
python3 "$ACCURACY_DIR/compute_accuracy.py" 2>&1 | tee -a "$REPORT"

log ""
log "============================================================"
log " BENCHMARK COMPLETE"
log " Performance report : $REPORT"
log " Accuracy metrics   : $ACCURACY_DIR/accuracy_metrics.csv"
log " Concordance matrix : $ACCURACY_DIR/concordance_matrix.csv"
log " Plots              : $ACCURACY_DIR/plots/"
log "============================================================"
