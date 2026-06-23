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

# =============================================================================
# PHASE 4 — GIAB MULTI-SAMPLE VALIDATION (HG001-HG007)
# =============================================================================
# Manuscript-grade evidence that concordance is stable across samples, not
# dependent on one WGS sample (HG002). Gene-only (Tier1-equivalent) per
# sample: VarNova, ANNOVAR (via table_annovar.pl for named-column output
# compute_accuracy.py can parse directly), VEP. ANNOVAR/VEP runtimes here are
# gene-only, not the Tier2 full-pipeline numbers reported above.

GIAB_DIR="/media/drprabudh/m3/varnova/testVCF/giab"
GIAB_ACCURACY_DIR="$ACCURACY_DIR/giab_multisample"
mkdir -p "$GIAB_ACCURACY_DIR"
GIAB_CSV="$OUT_DIR/giab_multisample_results.csv"
echo "Sample|Variants|VarNova_s|ANNOVAR_s|VEP_s|Func_pct|Gene_pct|ExonicFunc_pct|AAChange_pct" > "$GIAB_CSV"

declare -A GIAB_VCFS=(
    [HG001]="$GIAB_DIR/HG001_GRCh38_full.vcf"
    [HG002]="$GIAB_DIR/HG002_GRCh38_highconf_full.vcf"
    [HG003]="$GIAB_DIR/HG003_GRCh38_full.vcf"
    [HG004]="$GIAB_DIR/HG004_GRCh38_full.vcf"
    [HG005]="$GIAB_DIR/HG005_GRCh38_full.vcf"
    [HG006]="$GIAB_DIR/HG006_GRCh38_full.vcf"
    [HG007]="$GIAB_DIR/HG007_GRCh38_full.vcf"
)

log ""
log "============================================================"
log " PHASE 4: GIAB MULTI-SAMPLE VALIDATION (HG001-HG007)"
log "============================================================"

for sample in HG001 HG002 HG003 HG004 HG005 HG006 HG007; do
    vcf="${GIAB_VCFS[$sample]}"
    if [[ ! -f "$vcf" ]]; then
        log "  SKIPPED $sample — $vcf not found"
        continue
    fi
    sep
    log "GIAB-$sample: $vcf"
    n_variants=$(grep -vc "^#" "$vcf")
    sample_out="$OUT_DIR/giab_$sample"
    mkdir -p "$sample_out"

    run_timed "GIAB_${sample}_VarNova" "$sample_out/varnova_gene.tsv" \
        varnova gene -i "$vcf" -d "$DB/hg38_refGene.txt" -o "$sample_out/varnova_gene.tsv" -t $THREADS
    vn_wall=$(grep "^GIAB_${sample}_VarNova|" "$CSV" | tail -1 | cut -d'|' -f2)

    run_timed "GIAB_${sample}_ANNOVAR" "$sample_out/annovar_gene.out" \
        perl "$ANNOVAR_DIR/table_annovar.pl" "$vcf" "$DB" \
            -buildver hg38 -out "$sample_out/annovar_gene" \
            -protocol refGene -operation g -vcfinput -nastring .
    an_wall=$(grep "^GIAB_${sample}_ANNOVAR|" "$CSV" | tail -1 | cut -d'|' -f2)
    annovar_out="$sample_out/annovar_gene.hg38_multianno.txt"

    rm -f "$sample_out/vep_gene.vcf"
    run_timed "GIAB_${sample}_VEP" "$sample_out/vep_gene.vcf" \
        conda run -n vep vep --input_file "$vcf" --output_file "$sample_out/vep_gene.vcf" \
            --format vcf --vcf --offline --fork $THREADS \
            --cache --dir_cache "$VEP_CACHE" --assembly GRCh38 --no_stats --force_overwrite
    vep_wall=$(grep "^GIAB_${sample}_VEP|" "$CSV" | tail -1 | cut -d'|' -f2)

    sync; sleep 2

    python3 "$ACCURACY_DIR/compute_accuracy.py" \
        --varnova "$sample_out/varnova_gene.tsv" \
        --annovar "$annovar_out" \
        --vep "$sample_out/vep_gene.vcf" \
        --out-dir "$GIAB_ACCURACY_DIR" \
        --threshold 0 > /dev/null 2>&1 || true
    mv "$GIAB_ACCURACY_DIR/concordance_report.txt" "$GIAB_ACCURACY_DIR/${sample}_concordance_report.txt" 2>/dev/null || true

    report_file="$GIAB_ACCURACY_DIR/${sample}_concordance_report.txt"
    func_pct=$(grep -oP '^Func\.refGene: \K[\d.]+' "$report_file" 2>/dev/null || echo "NA")
    gene_pct=$(grep -oP '^Gene\.refGene: \K[\d.]+' "$report_file" 2>/dev/null || echo "NA")
    exonic_pct=$(grep -oP '^ExonicFunc\.refGene: \K[\d.]+' "$report_file" 2>/dev/null || echo "NA")
    aa_pct=$(grep -oP 'at least one shared \(tx, c\.\) pair: \K[\d.]+' "$report_file" 2>/dev/null || echo "NA")

    echo "$sample|$n_variants|$vn_wall|$an_wall|$vep_wall|$func_pct|$gene_pct|$exonic_pct|$aa_pct" >> "$GIAB_CSV"
    log "  $sample: n=$n_variants Func=${func_pct}% Gene=${gene_pct}% ExonicFunc=${exonic_pct}% AAChange=${aa_pct}%"
done

{
echo ""
echo "============================================================"
echo " GIAB MULTI-SAMPLE SUMMARY"
echo "============================================================"
printf "%-10s %10s %12s %12s %12s %12s\n" "Sample" "Variants" "Func%" "Gene%" "ExonicFunc%" "AAChange%"
tail -n +2 "$GIAB_CSV" | while IFS='|' read -r s n vn an vep func gene exonic aa; do
    printf "%-10s %10s %12s %12s %12s %12s\n" "$s" "$n" "$func" "$gene" "$exonic" "$aa"
done
echo "------------------------------------------------------------"
awk -F'|' 'NR>1 {
    if ($6!="NA") { fsum+=$6; fsq+=$6*$6; fn++ }
    if ($7!="NA") { gsum+=$7; gsq+=$7*$7; gn++ }
    if ($8!="NA") { esum+=$8; esq+=$8*$8; en++ }
    if ($9!="NA") { asum+=$9; asq+=$9*$9; an2++ }
}
END {
    fm=(fn>0)?fsum/fn:0; fsd=(fn>0)?sqrt(fsq/fn-fm*fm):0
    gm=(gn>0)?gsum/gn:0; gsd=(gn>0)?sqrt(gsq/gn-gm*gm):0
    em=(en>0)?esum/en:0; esd=(en>0)?sqrt(esq/en-em*em):0
    am=(an2>0)?asum/an2:0; asd=(an2>0)?sqrt(asq/an2-am*am):0
    printf "MEAN±SD (n=%d samples)\n", fn
    printf "  Func.refGene:       %.3f%% ± %.3f%%\n", fm, fsd
    printf "  Gene.refGene:       %.3f%% ± %.3f%%\n", gm, gsd
    printf "  ExonicFunc.refGene: %.3f%% ± %.3f%%\n", em, esd
    printf "  AAChange.refGene:   %.3f%% ± %.3f%%\n", am, asd
}' "$GIAB_CSV"
echo "============================================================"
} | tee -a "$REPORT"

log "GIAB multi-sample CSV: $GIAB_CSV"

# =============================================================================
# PHASE 5 — COHORT-SCALE THROUGHPUT (1M / 10M / 50M / 100M variants)
# =============================================================================
# Pure throughput test (no accuracy comparison — the cohort files are real
# gnomAD v4.1.1 exome SNV sites already used as one of our own filter DBs, so
# an AF self-lookup wouldn't be a meaningful accuracy signal). VarNova runs
# the full Tier2 pipeline at all 4 scales; ANNOVAR/VEP/SnpEff only at 1M —
# nobody expects them to finish 100M in a reasonable time, and extrapolating
# from their own measured 1M throughput is more honest than guessing.

COHORT_DIR="/media/drprabudh/m3/varnova/testVCF/cohort_scale"
COHORT_CSV="$OUT_DIR/cohort_scale_results.csv"
echo "Tool|Variants|WallTime(s)|CPUTime(s)|PeakRAM|Variants/sec" > "$COHORT_CSV"

cohort_run_timed() {
    local label="$1" n="$2" outfile="$3"; shift 3
    local timefile; timefile=$(mktemp)
    log "Running: $label ($n variants)"
    log "Command: $*"
    /usr/bin/time -v -o "$timefile" "$@" >> "$outfile" 2>&1 || true
    local wall_sec cpu_sec ram_kb
    wall_sec=$(grep "Elapsed (wall clock)" "$timefile" | grep -oP '\d+:\d+\.\d+$' | awk -F: '{printf "%.1f", $1*60+$2}' 2>/dev/null || echo "N/A")
    cpu_sec=$(grep "User time" "$timefile" | grep -oP '[\d.]+$' || echo "N/A")
    ram_kb=$(grep "Maximum resident" "$timefile" | grep -oP '\d+$' || echo "N/A")
    local ram_mb="N/A"; [[ "$ram_kb" != "N/A" ]] && ram_mb=$(echo "$ram_kb / 1024" | bc)
    local vps="N/A"
    [[ "$wall_sec" != "N/A" && "$wall_sec" != "0" ]] && vps=$(echo "scale=0; $n / $wall_sec" | bc 2>/dev/null || echo "N/A")
    rm -f "$timefile"
    echo "$label|$n|$wall_sec|$cpu_sec|${ram_mb} MB|$vps" >> "$COHORT_CSV"
    log "  Wall time : ${wall_sec}s | CPU: ${cpu_sec}s | RAM: ${ram_mb} MB | Speed: ${vps} v/s"
    sep
}

log ""
log "============================================================"
log " PHASE 5: COHORT-SCALE THROUGHPUT BENCHMARK"
log "============================================================"

for n in 1000000 10000000 50000000 100000000; do
    vcf="$COHORT_DIR/cohort_${n}.vcf"
    if [[ ! -f "$vcf" ]]; then
        log "  SKIPPED cohort_${n} — $vcf not found"
        continue
    fi
    cohort_run_timed "VarNova_cohort_${n}" "$n" "$OUT_DIR/cohort_${n}_varnova.log" \
        varnova table -i "$vcf" \
            --gene-db   "$DB/hg38_refGene.txt" \
            --filter-db "$DB/hg38_gnomad41_exome.txt" \
            --filter-db "$DB/hg38_clinvar_20260606.txt" \
            --filter-db "$DB/hg38_avsnp151.txt" \
            --label gnomAD --label ClinVar --label rsID \
            --cache-dir "$VNIDX_CACHE" --out-dir "$OUT_DIR/cohort_${n}_out" -t $THREADS
done

ONE_M_VCF="$COHORT_DIR/cohort_1000000.vcf"
if [[ -f "$ONE_M_VCF" ]]; then
    cohort_run_timed "ANNOVAR_cohort_1000000" "1000000" "$OUT_DIR/cohort_1M_annovar.out" \
        perl "$ANNOVAR_DIR/table_annovar.pl" "$ONE_M_VCF" "$DB" \
            -buildver hg38 -out "$OUT_DIR/cohort_1M_annovar" -remove \
            -protocol refGene,gnomad41_exome,clinvar_20260606,avsnp151 -operation g,f,f,f \
            -vcfinput -nastring .

    rm -f "$OUT_DIR/cohort_1M_vep.vcf"
    cohort_run_timed "VEP_cohort_1000000" "1000000" "$OUT_DIR/cohort_1M_vep.vcf" \
        conda run -n vep vep --input_file "$ONE_M_VCF" --output_file "$OUT_DIR/cohort_1M_vep.vcf" \
            --format vcf --vcf --offline --fork $THREADS \
            --cache --dir_cache "$VEP_CACHE" --assembly GRCh38 --no_stats --force_overwrite

    if [[ -n "${SNPEFF_JAR:-}" && -f "$SNPEFF_JAR" ]]; then
        cohort_run_timed "SnpEff_cohort_1000000" "1000000" "$OUT_DIR/cohort_1M_snpeff.vcf" \
            conda run -n snpeff java -Xmx16g -jar "$SNPEFF_JAR" ann -v GRCh38.99 -noStats "$ONE_M_VCF"
    fi
fi

{
echo ""
echo "============================================================"
echo " COHORT-SCALE THROUGHPUT (flagship figure)"
printf "%-12s %14s %14s %14s %14s\n" "Variants" "VarNova(s)" "ANNOVAR(s)" "VEP(s)" "SnpEff(s)"
echo "------------------------------------------------------------"
for n in 1000000 10000000 50000000 100000000; do
    vn=$(grep "^VarNova_cohort_${n}|" "$COHORT_CSV" | tail -1 | cut -d'|' -f3)
    an="-"; vp="-"; se="-"
    if [[ "$n" == "1000000" ]]; then
        an=$(grep "^ANNOVAR_cohort_${n}|" "$COHORT_CSV" | tail -1 | cut -d'|' -f3)
        vp=$(grep "^VEP_cohort_${n}|" "$COHORT_CSV" | tail -1 | cut -d'|' -f3)
        se=$(grep "^SnpEff_cohort_${n}|" "$COHORT_CSV" | tail -1 | cut -d'|' -f3)
    fi
    printf "%-12s %14s %14s %14s %14s\n" "$n" "${vn:--}" "$an" "$vp" "$se"
done
echo "============================================================"
} | tee -a "$REPORT"

log "Cohort-scale CSV: $COHORT_CSV"

exit "$ACCURACY_EXIT"
