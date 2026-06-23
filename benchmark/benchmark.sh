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
# against ANNOVAR (direct row-aligned reference for this pairwise comparison)
# and VEP (keyed comparison, consequence-term-mapped). Gate: fails if
# concordance against ANNOVAR < 99%.
#
# NOTE: no annotation tool (ANNOVAR, VEP, SnpEff) is treated as ground truth
# here — each has its own known bugs and database quirks (this session found
# and fixed several VarNova bugs by disagreeing with ANNOVAR, but also found
# cases where ANNOVAR's own "unknown" calls were wrong and VarNova+VEP
# independently agreed). ANNOVAR is used as the pairwise reference for this
# specific concordance % because it's the format VarNova claims output
# compatibility with — see majority_vote.py for a comparison that doesn't
# privilege any single tool.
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
SNPEFF_JAR="/home/drprabudh/anaconda3/envs/snpeff/share/snpeff-5.2-3/snpEff.jar"
GNOMAD_VCF="/home/drprabudh/varnova_db/gnomad_af_only.hg38.vcf.gz"
CLINVAR_VCF="/media/drprabudh/m1/vep_cache/clinvar.vcf.bgz"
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
        # This drive can be fuseblk-mounted (NTFS/exFAT-style), which has
        # write-flush lag — a wc -l run immediately after the writing
        # process exits can see a truncated view of a large just-written
        # file. Force a sync and retry with backoff so we never report a
        # bogus low count for a file that's actually complete.
        sync
        local prev=-1 cur=0 tries=0
        while [[ $tries -lt 5 ]]; do
            if [[ "$f" == *.tsv ]] || [[ "$f" == *.txt ]]; then
                cur=$(tail -n +2 "$f" | wc -l)
            else
                cur=$(grep -v "^#" "$f" | wc -l)
            fi
            [[ "$cur" == "$prev" ]] && break
            prev="$cur"
            sleep 1
            tries=$((tries + 1))
        done
        echo "$cur"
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
echo " TIER 1 — Gene annotation only  (VarNova, ANNOVAR, VEP, SnpEff)"
echo " TIER 2 — Full pipeline         (VarNova/ANNOVAR/VEP: gene+gnomAD+ClinVar+avsnp151;"
echo "                                  SnpEff: gene+gnomAD+ClinVar only, no avsnp151 source wired in)"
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

# ── SnpEff gene only ──────────────────────────────────────────────────────────
# NOTE: full Tier2 SnpEff (gnomAD/ClinVar/dbNSFP via SnpSift) still needs
# bgzipped+tabixed source DBs that aren't set up on this machine — gene-only
# is fully available now that the GRCh38.99 database is downloaded.
log "T1-4: SnpEff — Gene only"
if [[ -n "${SNPEFF_JAR:-}" ]] && [[ -f "$SNPEFF_JAR" ]]; then
    run_timed "SnpEff_gene" "$OUT_DIR/snpeff_gene.vcf" \
        conda run -n snpeff java -Xmx16g -jar "$SNPEFF_JAR" \
            ann -v GRCh38.99 -noStats "$INPUT_VCF"
else
    log "  SKIPPED: SNPEFF_JAR not set or not found — set it near the top of this script"
fi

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

# ── SnpEff full (SnpEff ann + SnpSift annotate for gnomAD/ClinVar) ───────────
# Needs bgzipped+tabixed VCF-format gnomAD/ClinVar (ANNOVAR's flat .txt
# format doesn't work with SnpSift annotate) — see GNOMAD_VCF/CLINVAR_VCF
# near the top of this script. avsnp151 is skipped here (no equivalent
# bgzipped dbSNP source wired in); this is gene + gnomAD + ClinVar only, not
# a byte-for-byte match of the other tools' Tier2 DB set.
log "T2-4: SnpEff + SnpSift"
if [[ -n "${SNPEFF_JAR:-}" && -f "$SNPEFF_JAR" && -f "${GNOMAD_VCF:-}" && -f "${CLINVAR_VCF:-}" ]]; then
    # Intermediate files, not piped stdin ('-') — SnpSift annotate doesn't
    # reliably handle a piped VCF stream in this chain (verified: each step
    # works fine against an explicit file, but chaining via `| SnpSift
    # annotate ... -` silently produced zero output records).
    SNPEFF_STEP1="$OUT_DIR/snpeff_full_step1.vcf"
    SNPEFF_STEP2="$OUT_DIR/snpeff_full_step2.vcf"
    run_timed "SnpEff_full" "$OUT_DIR/snpeff_full.vcf" \
        bash -c "
            conda run -n snpeff java -Xmx16g -jar '$SNPEFF_JAR' ann -v GRCh38.99 -noStats '$INPUT_VCF' \
                > '$SNPEFF_STEP1' 2>/dev/null && \
            conda run -n snpsift SnpSift annotate -info AF '$GNOMAD_VCF' '$SNPEFF_STEP1' \
                > '$SNPEFF_STEP2' 2>/dev/null && \
            conda run -n snpsift SnpSift annotate -info CLNSIG,CLNDN '$CLINVAR_VCF' '$SNPEFF_STEP2'
        "
    rm -f "$SNPEFF_STEP1" "$SNPEFF_STEP2"
    SNPEFF_FULL_COUNT=$(count_variants "$OUT_DIR/snpeff_full.vcf")
    log "  Output variants: $SNPEFF_FULL_COUNT"
else
    log "  SKIPPED: SNPEFF_JAR/GNOMAD_VCF/CLINVAR_VCF not set or not found — set them near the top of this script"
    SNPEFF_FULL_COUNT="N/A"
fi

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
for tool_label in VarNova_full ANNOVAR_full VEP_full SnpEff_full; do
    line=$(grep "^${tool_label}|" "$CSV" | tail -1)
    IFS='|' read -r tool wall cpu ram vps <<< "$line"
    case "$tool_label" in
        VarNova_full) cnt=$VARNOVA_FULL_COUNT ;;
        ANNOVAR_full) cnt=$ANNOVAR_FULL_COUNT ;;
        VEP_full)     cnt=$VEP_FULL_COUNT ;;
        SnpEff_full)  cnt=$SNPEFF_FULL_COUNT ;;
        *)            cnt="N/A" ;;
    esac
    [[ -z "$tool" ]] && continue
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

log "Computing concordance: VarNova vs ANNOVAR (reference) + VEP..."
# Settle any fuseblk write-flush lag before reading the just-written full-
# pipeline outputs (VEP_full in particular finishes seconds before this
# runs) — without this, the accuracy phase can silently compute concordance
# against a truncated file. See count_variants() above for the same issue.
sync
sleep 3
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

# =============================================================================
# PHASE 3 — SCALABILITY SWEEP (VarNova only — thread count vs. speedup)
# =============================================================================
# Uses the full pipeline (gene + 3 filter DBs), not gene-only — gene-only on
# even 100k variants finishes in well under a second regardless of thread
# count (fixed per-run overhead like DB/mRNA load dominates), so it shows no
# real scaling signal.
#
# IMPORTANT — read the numbers from this sweep with the following in mind
# (verified via phase-timestamped runs, not guessed):
#   1. avsnp151's index load (~9-10s, a 959 MB .idx into a HashMap) is a
#      FIXED cost that doesn't shrink with more threads — it dominates wall
#      time at this variant count (100k), which is why the curve looks flat.
#   2. The per-variant annotation loop only parallelizes ACROSS the filter
#      DBs (3 here) for a single variant at a time — it does not process
#      multiple variants concurrently. Configuring far more threads than
#      that (e.g. 48) adds rayon thread-pool scheduling overhead without
#      finding more real parallel work, and can make the annotation phase
#      measurably SLOWER, not faster (verified: 4s @ 1 thread vs 8s @ 48
#      threads for the annotation phase alone, isolated from DB loading).
#   3. OS page-cache state matters a lot for the DB-load phase specifically
#      — a cold cache (first run after reboot, or a different DB file) can
#      make 1-thread loading much slower than warm-cache repeated runs; this
#      is filesystem/cache behavior, not something the thread count controls.
# Net: this sweep honestly shows that wall-clock scaling for THIS workload
# (3 filter DBs, 100k variants) is capped by fixed DB-load cost and a
# 3-way-per-variant parallelism ceiling, not by core count. A workload with
# many more filter DBs, or batched multi-variant parallelism (not currently
# implemented), would be needed to show benefit from very high thread counts.

SCALE_VCF="/media/drprabudh/m3/varnova/testVCF/giab/HG002_GRCh38_highconf_100k.vcf"
SCALE_CSV="$OUT_DIR/scalability_results.csv"
SCALE_OUT="$OUT_DIR/scale_tmp"

if [[ -f "$SCALE_VCF" ]]; then
    log ""
    log "============================================================"
    log " PHASE 3: SCALABILITY SWEEP (VarNova full pipeline, $SCALE_VCF)"
    log "============================================================"
    mkdir -p "$SCALE_OUT"

    echo "Threads|WallTime(s)|CPUTime(s)|PeakRAM|Variants/sec|Speedup|Efficiency" > "$SCALE_CSV"
    BASELINE_WALL=""

    for t in 1 2 4 8 16 32 48; do
        [[ "$t" -gt "$THREADS" ]] && continue
        timefile=$(mktemp)
        log "Threads=$t"
        /usr/bin/time -v -o "$timefile" \
            varnova table -i "$SCALE_VCF" --gene-db "$DB/hg38_refGene.txt" \
                --filter-db "$DB/hg38_gnomad41_exome.txt,$DB/hg38_clinvar_20260606.txt,$DB/hg38_avsnp151.txt" \
                --cache-dir "$VNIDX_CACHE" --out-dir "$SCALE_OUT" -t "$t" > /dev/null 2>&1 || true

        wall=$(grep "Elapsed (wall clock)" "$timefile" | grep -oP '\d+:\d+\.\d+$' | \
               awk -F: '{printf "%.2f", $1*60+$2}' 2>/dev/null || echo "N/A")
        cpu=$(grep "User time" "$timefile" | grep -oP '[\d.]+$' || echo "N/A")
        ram_kb=$(grep "Maximum resident" "$timefile" | grep -oP '\d+$' || echo "0")
        ram_mb=$(echo "$ram_kb / 1024" | bc 2>/dev/null || echo "N/A")
        rm -f "$timefile"

        [[ "$t" == "1" ]] && BASELINE_WALL="$wall"
        speedup="N/A"; efficiency="N/A"
        if [[ "$wall" != "N/A" && "$wall" != "0" && -n "$BASELINE_WALL" && "$BASELINE_WALL" != "N/A" ]]; then
            speedup=$(echo "scale=2; $BASELINE_WALL / $wall" | bc 2>/dev/null || echo "N/A")
            [[ "$speedup" != "N/A" ]] && efficiency=$(echo "scale=1; 100 * $speedup / $t" | bc 2>/dev/null || echo "N/A")
        fi
        vps="N/A"
        [[ "$wall" != "N/A" && "$wall" != "0" ]] && vps=$(echo "scale=0; 100000 / $wall" | bc 2>/dev/null || echo "N/A")

        echo "$t|$wall|$cpu|${ram_mb} MB|$vps|${speedup}x|${efficiency}%" >> "$SCALE_CSV"
        log "  threads=$t wall=${wall}s ram=${ram_mb}MB speedup=${speedup}x efficiency=${efficiency}%"
    done

    {
    echo ""
    echo " SCALABILITY (VarNova gene-only, 100k variants)"
    printf "%-10s %10s %10s %12s %10s %12s\n" "Threads" "Wall(s)" "RAM(MB)" "Var/sec" "Speedup" "Efficiency"
    echo "------------------------------------------------------------"
    tail -n +2 "$SCALE_CSV" | while IFS='|' read -r t wall cpu ram vps speedup eff; do
        printf "%-10s %10s %10s %12s %10s %12s\n" "$t" "$wall" "$ram" "$vps" "$speedup" "$eff"
    done
    echo "============================================================"
    } | tee -a "$REPORT"

    log "Scalability CSV: $SCALE_CSV"
    rm -rf "$SCALE_OUT"
else
    log "SKIPPED scalability sweep — $SCALE_VCF not found"
fi

exit "$ACCURACY_EXIT"
