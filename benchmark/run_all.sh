#!/usr/bin/env bash
# =============================================================================
# VarNova — Complete Reproducible Benchmark Suite
#
# Runs all four independent benchmarks in sequence and generates
# publication-ready tables and figure CSVs.
#
# Design:
#   Each benchmark is fully independent — it can be run standalone or via
#   this master script. All four share configuration from config.sh.
#
# Benchmarks:
#   1. performance/   — VarNova vs ANNOVAR vs VEP vs SnpEff (28M real GIAB variants)
#   2. scalability/   — VarNova only, dataset-size + thread scaling
#   3. clinvar/       — Biological validation against ClinVar 95,599 P/LP
#   4. giab/          — GIAB robustness across HG001–HG007
#
# Outputs:
#   benchmark/results/performance_<timestamp>/performance_summary.tsv
#   benchmark/results/scalability_<timestamp>/scalability.tsv
#   benchmark/results/scalability_<timestamp>/thread_scaling.tsv
#   benchmark/results/clinvar_<timestamp>/clinvar_results.tsv
#   benchmark/results/giab_<timestamp>/giab_results.tsv
#   benchmark/manuscript_tables/table1_performance.tsv
#   benchmark/manuscript_tables/table2_scalability.tsv
#   benchmark/manuscript_tables/table3_clinvar.tsv
#   benchmark/manuscript_tables/table4_giab.tsv
#   benchmark/manuscript_tables/figure{1,2a,2b,3,4}_*.csv
#   benchmark/manuscript_tables/statistics.txt
#   benchmark/manuscript_tables/software_versions.txt
#
# Prerequisites:
#   cargo build --release -p varnova
#   ANNOVAR installed at /media/drprabudh/m1/annovar2025/annovar/
#   VEP conda environment 'vep' with cache at /media/drprabudh/m1/vep_cache
#   SnpEff conda environment 'snpeff'
#   All 7 GIAB VCFs in testVCF/giab/
#   ClinVar gold VCF + truth TSV in testVCF/clinvar_gold/
#
# Usage:
#   bash benchmark/run_all.sh [--skip-performance] [--skip-scalability]
#                             [--skip-clinvar] [--skip-giab]
#                             [--skip-annovar]    (omit ANNOVAR from GIAB)
#                             [--tables-only]     (only regenerate tables)
# =============================================================================

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/config.sh"

SKIP_PERF=0
SKIP_SCALE=0
SKIP_CLINVAR=0
SKIP_GIAB=0
SKIP_ANNOVAR_GIAB=0
TABLES_ONLY=0

while [[ $# -gt 0 ]]; do
    case $1 in
        --skip-performance)  SKIP_PERF=1 ;;
        --skip-scalability)  SKIP_SCALE=1 ;;
        --skip-clinvar)      SKIP_CLINVAR=1 ;;
        --skip-giab)         SKIP_GIAB=1 ;;
        --skip-annovar)      SKIP_ANNOVAR_GIAB=1 ;;
        --tables-only)       TABLES_ONLY=1 ;;
        *) die "Unknown option: $1" ;;
    esac
    shift
done

SUITE_START=$(date +%s%3N)
log "==================================================================="
log " VarNova Benchmark Suite"
log " Start: $(date '+%Y-%m-%d %H:%M:%S')"
log " Threads: ${THREADS}"
log "==================================================================="

# ── 0. Build VarNova if not already built ────────────────────────────────────
if [[ "${TABLES_ONLY}" -eq 0 ]]; then
    if [[ ! -f "${VARNOVA}" ]]; then
        log ""
        log "--- Building VarNova (release) ---"
        cargo build --release -p varnova \
            --manifest-path "${REPO_ROOT}/Cargo.toml" \
            2>&1 | tail -5
        require_file "${VARNOVA}"
    fi
    log "VarNova binary: ${VARNOVA}"
    "${VARNOVA}" --version 2>&1 | head -1 || true
fi

# ── 1. Prepare datasets ───────────────────────────────────────────────────────
if [[ "${TABLES_ONLY}" -eq 0 ]]; then
    log ""
    log "=== Preparing datasets ==="
    bash "${SCRIPT_DIR}/scalability/prepare_datasets.sh"
fi

# ── 2. Benchmark 1: Performance ──────────────────────────────────────────────
PERF_OUT=""
if [[ "${TABLES_ONLY}" -eq 0 && "${SKIP_PERF}" -eq 0 ]]; then
    log ""
    log "==================================================================="
    log " Benchmark 1/4 — Computational Performance"
    log "==================================================================="
    PERF_OUT="${REPO_ROOT}/benchmark/results/performance_$(date +%Y%m%d_%H%M%S)"
    bash "${SCRIPT_DIR}/performance/run_performance.sh" --out-dir "${PERF_OUT}"
else
    log "Benchmark 1 (performance): SKIPPED"
fi

# ── 3. Benchmark 2: Scalability ───────────────────────────────────────────────
SCALE_OUT=""
if [[ "${TABLES_ONLY}" -eq 0 && "${SKIP_SCALE}" -eq 0 ]]; then
    log ""
    log "==================================================================="
    log " Benchmark 2/4 — VarNova Scalability"
    log "==================================================================="
    SCALE_OUT="${REPO_ROOT}/benchmark/results/scalability_$(date +%Y%m%d_%H%M%S)"
    bash "${SCRIPT_DIR}/scalability/run_scalability.sh" --out-dir "${SCALE_OUT}"
else
    log "Benchmark 2 (scalability): SKIPPED"
fi

# ── 4. Benchmark 3: ClinVar biological validation ─────────────────────────────
CLINVAR_OUT=""
if [[ "${TABLES_ONLY}" -eq 0 && "${SKIP_CLINVAR}" -eq 0 ]]; then
    log ""
    log "==================================================================="
    log " Benchmark 3/4 — ClinVar Biological Validation"
    log "==================================================================="
    CLINVAR_OUT="${REPO_ROOT}/benchmark/results/clinvar_$(date +%Y%m%d_%H%M%S)"
    bash "${SCRIPT_DIR}/clinvar/run_clinvar.sh" --out-dir "${CLINVAR_OUT}"
else
    log "Benchmark 3 (clinvar): SKIPPED"
fi

# ── 5. Benchmark 4: GIAB robustness ──────────────────────────────────────────
GIAB_OUT=""
if [[ "${TABLES_ONLY}" -eq 0 && "${SKIP_GIAB}" -eq 0 ]]; then
    log ""
    log "==================================================================="
    log " Benchmark 4/4 — GIAB Robustness Validation"
    log "==================================================================="
    GIAB_OUT="${REPO_ROOT}/benchmark/results/giab_$(date +%Y%m%d_%H%M%S)"
    GIAB_ARGS="--out-dir ${GIAB_OUT}"
    [[ "${SKIP_ANNOVAR_GIAB}" -eq 1 ]] && GIAB_ARGS="${GIAB_ARGS} --skip-annovar"
    bash "${SCRIPT_DIR}/giab/run_giab.sh" ${GIAB_ARGS}
else
    log "Benchmark 4 (giab): SKIPPED"
fi

# ── 6. Generate manuscript tables ─────────────────────────────────────────────
log ""
log "==================================================================="
log " Generating publication-ready tables"
log "==================================================================="

TABLE_OUT="${REPO_ROOT}/benchmark/manuscript_tables"
mkdir -p "${TABLE_OUT}"

TABLE_ARGS=(
    --results-dir "${REPO_ROOT}/benchmark/results"
    --out-dir "${TABLE_OUT}"
)
[[ -n "${PERF_OUT}"    ]] && TABLE_ARGS+=(--perf-dir    "${PERF_OUT}")
[[ -n "${SCALE_OUT}"   ]] && TABLE_ARGS+=(--scale-dir   "${SCALE_OUT}")
[[ -n "${CLINVAR_OUT}" ]] && TABLE_ARGS+=(--clinvar-dir "${CLINVAR_OUT}")
[[ -n "${GIAB_OUT}"    ]] && TABLE_ARGS+=(--giab-dir    "${GIAB_OUT}")

python3 "${GENERATE_TABLES_PY}" "${TABLE_ARGS[@]}"

# ── 7. Validation: verify all outputs exist and are non-empty ─────────────────
log ""
log "==================================================================="
log " Validating outputs"
log "==================================================================="

FAIL=0
for f in \
    "${TABLE_OUT}/table1_performance.tsv" \
    "${TABLE_OUT}/table2_scalability.tsv" \
    "${TABLE_OUT}/table3_clinvar.tsv" \
    "${TABLE_OUT}/table4_giab.tsv" \
    "${TABLE_OUT}/figure1_performance.csv" \
    "${TABLE_OUT}/figure2a_size_scaling.csv" \
    "${TABLE_OUT}/figure3_clinvar.csv" \
    "${TABLE_OUT}/figure4_giab.csv" \
    "${TABLE_OUT}/statistics.txt" \
    "${TABLE_OUT}/software_versions.txt" \
; do
    if [[ -f "$f" && -s "$f" ]]; then
        printf "  OK  %s\n" "$(basename $f)"
    elif [[ ! -f "$f" ]]; then
        printf "  MISSING  %s\n" "$(basename $f)" >&2
        FAIL=1
    else
        printf "  EMPTY    %s\n" "$(basename $f)" >&2
        FAIL=1
    fi
done

SUITE_END=$(date +%s%3N)
SUITE_SEC=$(awk "BEGIN{printf \"%.1f\", (${SUITE_END}-${SUITE_START})/1000}")

log ""
log "==================================================================="
log " Benchmark suite complete in ${SUITE_SEC}s"
log " Tables: ${TABLE_OUT}"
log "==================================================================="

[[ "${FAIL}" -eq 0 ]] || {
    log "WARN: some outputs are missing or empty — check individual benchmark logs"
    exit 1
}
