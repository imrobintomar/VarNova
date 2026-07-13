#!/usr/bin/env bash
# =============================================================================
# Convert ANNOVAR filter databases to VarNova .vnidx format
#
# Reads paths from benchmark/config.sh — no hardcoded paths here.
# Output goes to ${VNIDX_CACHE} (default: ~/varnova_db).
#
# Run time estimates (NVMe SSD output, HDD input):
#   ClinVar       ~2.4 GB   →  ~2-5 min
#   gnomAD exome  ~18 GB    →  ~15-30 min
#   avsnp151      ~28 GB    →  already done (skipped)
#   dbnsfp47a     ~82 GB    →  ~60-120 min
#   gnomAD genome ~96 GB    →  ~90-150 min
#
# Usage:
#   bash benchmark/convert_databases.sh [--dry-run] [--skip-large]
#
#   --dry-run     Print commands without executing
#   --skip-large  Skip dbnsfp47a and gnomad41_genome (>50 GB each)
# =============================================================================

set -uo pipefail
source "$(dirname "$0")/config.sh"

DRY_RUN=false
SKIP_LARGE=false
while [[ $# -gt 0 ]]; do
    case $1 in
        --dry-run)    DRY_RUN=true ;;
        --skip-large) SKIP_LARGE=true ;;
        *) die "Unknown option: $1" ;;
    esac
    shift
done

mkdir -p "${VNIDX_CACHE}"

log "==================================================================="
log " VarNova Database Conversion"
log " Source (ANNOVAR DB) : ${ANNOVAR_DB}"
log " Output (vnidx cache): ${VNIDX_CACHE}"
log " VarNova binary      : ${VARNOVA}"
log "==================================================================="

require_file "${VARNOVA}"

# ── Helper: convert one database, skip if .vnidx already exists ───────────────
convert_db() {
    local src="$1"
    local label="$2"
    local vnidx="${VNIDX_CACHE}/$(basename "${src}").vnidx"

    if [[ -f "${vnidx}" ]]; then
        log "[${label}] already exists — skipping: ${vnidx}"
        return 0
    fi

    require_file "${src}"
    local size_gb
    size_gb=$(du -BG "${src}" 2>/dev/null | awk '{print $1}' | tr -d 'G')
    log "[${label}] converting ${size_gb} GB → ${vnidx}"

    if $DRY_RUN; then
        echo "  DRY-RUN: ${VARNOVA} convert ${src} --out-dir ${VNIDX_CACHE}"
        return 0
    fi

    local t0 t1 elapsed
    t0=$(date +%s)
    "${VARNOVA}" convert "${src}" --out-dir "${VNIDX_CACHE}" -v
    t1=$(date +%s)
    elapsed=$(( t1 - t0 ))
    log "[${label}] done in ${elapsed}s → ${vnidx}"
}

# ── Conversions in order of size (smallest first) ─────────────────────────────

log ""
log "--- Step 1/5: ClinVar 2026-06 (2.4 GB) ---"
convert_db "${FILTER_CLINVAR}" "clinvar_20260606"

log ""
log "--- Step 2/5: gnomAD 4.1.1 exome (18 GB) ---"
convert_db "${FILTER_GNOMAD411_EXOME}" "gnomad411_exome"

log ""
log "--- Step 3/5: avsnp151 (28 GB) ---"
convert_db "${FILTER_AVSNP151}" "avsnp151"

if $SKIP_LARGE; then
    log ""
    log "--- Skipping large databases (--skip-large) ---"
    log "    dbnsfp47a (82 GB) and gnomad41_genome (96 GB) not converted."
    log "    Re-run without --skip-large when time permits."
else
    log ""
    log "--- Step 4/5: dbNSFP 4.7a (82 GB) ---"
    convert_db "${FILTER_DBNSFP}" "dbnsfp47a"

    log ""
    log "--- Step 5/5: gnomAD 4.1 genome (96 GB) ---"
    convert_db "${FILTER_GNOMAD41_GENOME}" "gnomad41_genome"
fi

# ── Summary ───────────────────────────────────────────────────────────────────
log ""
log "==================================================================="
log " Conversion complete. vnidx files in ${VNIDX_CACHE}:"
ls -lh "${VNIDX_CACHE}"/*.vnidx 2>/dev/null | awk '{print "  " $5 "\t" $9}' || log "  (none found)"
log ""
log " Run the performance benchmark with filter DBs:"
log "   bash benchmark/performance/run_performance.sh"
log "==================================================================="
