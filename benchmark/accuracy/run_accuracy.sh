#!/usr/bin/env bash
# =============================================================================
# Benchmark — Biological Accuracy (ClinVar Gold Standard, 4-tool comparison)
#
# Runs VarNova, ANNOVAR, VEP, and SnpEff on the ClinVar gold VCF
# (95,599 high-confidence Pathogenic/Likely_pathogenic variants, GRCh38)
# and evaluates annotation concordance with ClinVar's own curated records.
#
# Terminology: "concordance" throughout — ClinVar is the reference dataset,
# not an infallible ground truth. Submitters may choose different valid
# transcripts; curation is ongoing. See feedback_no_ground_truth memory.
#
# Metrics:
#   • Gene concordance          (all 4 tools)
#   • Transcript concordance    (VarNova + ANNOVAR only — RefSeq-based)
#   • HGVS.c concordance        (VarNova + ANNOVAR only — RefSeq-based)
#   • HGVS.p concordance        (VarNova + ANNOVAR only — RefSeq-based)
#   • Consequence concordance   (all 4 tools — mapped to 6-class vocabulary)
#
# Usage:
#   bash benchmark/accuracy/run_accuracy.sh [--out-dir DIR]
#
# Optional env overrides (same pattern as performance benchmark):
#   CLINVAR_VCF=/path/to/other.vcf bash benchmark/accuracy/run_accuracy.sh
# =============================================================================

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config.sh"

RUN_TAG="$(date +%Y%m%d_%H%M%S)"
OUT_DIR="${REPO_ROOT}/benchmark/results/accuracy_${RUN_TAG}"
while [[ $# -gt 0 ]]; do
    case $1 in
        --out-dir) OUT_DIR="$2"; shift ;;
        --out-dir=*) OUT_DIR="${1#*=}" ;;
        *) die "Unknown option: $1" ;;
    esac
    shift
done
mkdir -p "${OUT_DIR}"

log "==================================================================="
log " Accuracy Benchmark — ClinVar Gold Standard (4-tool comparison)"
log " ClinVar VCF  : ${CLINVAR_VCF}"
log " Truth TSV    : ${CLINVAR_TRUTH}"
log " Output dir   : ${OUT_DIR}"
log "==================================================================="

require_file "${VARNOVA}"
require_file "${CLINVAR_VCF}"
require_file "${CLINVAR_TRUTH}"

N_CLINVAR=$(count_vcf "${CLINVAR_VCF}")
log "Variants in gold VCF: ${N_CLINVAR}"

# ── VEP binary (from conda env, same as performance benchmark) ────────────────
VEP_ENV_BIN="${HOME}/anaconda3/envs/vep/bin"
VEP_BIN="${VEP_ENV_BIN}/vep"

# Gene-model flags: use RefSeq cache if available, else fall back to Ensembl
if [[ -d "${VEP_CACHE}/${VEP_REFSEQ_SPECIES}" ]]; then
    VEP_SPECIES_FLAGS="--species homo_sapiens --refseq"
    log "VEP: RefSeq cache found (${VEP_REFSEQ_SPECIES})"
else
    VEP_SPECIES_FLAGS=""
    log "VEP: RefSeq cache not found — using default Ensembl cache"
fi

# ── 1. VarNova ────────────────────────────────────────────────────────────────
log ""
log "--- [1/4] VarNova on ClinVar gold (gene annotation only) ---"
VN_OUT="${OUT_DIR}/varnova_clinvar.tsv"
t0=$(date +%s%3N)
"${VARNOVA}" table \
    --input "${CLINVAR_VCF}" \
    --gene-db "${ANNOVAR_DB}/hg38_refGene.txt" \
    --threads "${THREADS}" \
    -o "${VN_OUT}" \
    2>"${OUT_DIR}/varnova.log"
t1=$(date +%s%3N)
log "  Done in $(awk "BEGIN{printf \"%.1f\", ($t1-$t0)/1000}")s — $(wc -l < "${VN_OUT}") rows"

# ── 2. ANNOVAR ────────────────────────────────────────────────────────────────
log ""
log "--- [2/4] ANNOVAR on ClinVar gold (refGene annotation) ---"
AN_INPUT="${CLINVAR_VCF}.avinput"

# Reuse pre-converted avinput if it exists in the testVCF dir
if [[ -f "${AN_INPUT}" ]]; then
    log "  Reusing existing avinput: ${AN_INPUT}"
else
    log "  Converting VCF → avinput ..."
    t0=$(date +%s%3N)
    perl "${ANNOVAR_CONVERT_PL}" \
        -format vcf4 "${CLINVAR_VCF}" \
        -outfile "${CLINVAR_VCF}" \
        -includeinfo 2>"${OUT_DIR}/annovar_convert.log" || true
    t1=$(date +%s%3N)
    log "  Conversion: $(awk "BEGIN{printf \"%.1f\", ($t1-$t0)/1000}")s"
fi

AN_OUT_PREFIX="${OUT_DIR}/annovar_clinvar"
t0=$(date +%s%3N)
perl "${ANNOVAR_TABLE_PL}" \
    "${AN_INPUT}" "${ANNOVAR_DB}" \
    -buildver hg38 \
    -out "${AN_OUT_PREFIX}" \
    -remove \
    -protocol refGene \
    -operation g \
    -nastring . \
    2>"${OUT_DIR}/annovar.log" || true
t1=$(date +%s%3N)
AN_TSV="${AN_OUT_PREFIX}.hg38_multianno.txt"
log "  Done in $(awk "BEGIN{printf \"%.1f\", ($t1-$t0)/1000}")s — $(wc -l < "${AN_TSV}" 2>/dev/null || echo '?') rows"

# ── 3. VEP ───────────────────────────────────────────────────────────────────
log ""
log "--- [3/4] VEP on ClinVar gold (--hgvs --symbol, gene annotation only) ---"
VEP_OUT="${OUT_DIR}/vep_clinvar.vcf"
if [[ -f "${VEP_BIN}" ]]; then
    t0=$(date +%s%3N)
    env PATH="${VEP_ENV_BIN}:${PATH}" \
    "${VEP_BIN}" \
        --input_file  "${CLINVAR_VCF}" \
        --output_file "${VEP_OUT}" \
        --format vcf --vcf --offline \
        --fork "${THREADS}" \
        --cache --dir_cache "${VEP_CACHE}" \
        --assembly GRCh38 \
        ${VEP_SPECIES_FLAGS} \
        --use_given_ref \
        --hgvs --symbol \
        --no_stats --force_overwrite \
        2>"${OUT_DIR}/vep.log"
    t1=$(date +%s%3N)
    log "  Done in $(awk "BEGIN{printf \"%.1f\", ($t1-$t0)/1000}")s"
else
    log "  SKIPPED: VEP binary not found at ${VEP_BIN}"
    VEP_OUT=""
fi

# ── 4. SnpEff ────────────────────────────────────────────────────────────────
log ""
log "--- [4/4] SnpEff on ClinVar gold ---"
SNPEFF_OUT="${OUT_DIR}/snpeff_clinvar.vcf"

# Determine which SnpEff DB is available
SNPEFF_AVAIL_DB="${SNPEFF_DB}"
if ! conda run -n snpeff java -jar "${SNPEFF_JAR}" databases 2>/dev/null \
        | grep -q "^${SNPEFF_DB}" 2>/dev/null; then
    SNPEFF_AVAIL_DB="GRCh38.p14"
    log "  ${SNPEFF_DB} not found — falling back to GRCh38.p14"
fi

t0=$(date +%s%3N)
conda run -n snpeff java -Xmx8g -jar "${SNPEFF_JAR}" \
    -v "${SNPEFF_AVAIL_DB}" \
    "${CLINVAR_VCF}" \
    > "${SNPEFF_OUT}" \
    2>"${OUT_DIR}/snpeff.log" || true
t1=$(date +%s%3N)
log "  Done in $(awk "BEGIN{printf \"%.1f\", ($t1-$t0)/1000}")s — $(grep -c "^[^#]" "${SNPEFF_OUT}" 2>/dev/null || echo 0) variants annotated"

# ── 5. Multi-tool concordance analysis ───────────────────────────────────────
log ""
log "--- Computing multi-tool concordance vs ClinVar gold standard ---"

PYTHON_SCRIPT="${SCRIPT_DIR}/compute_clinvar_accuracy.py"
REPORT="${OUT_DIR}/accuracy_report.txt"
RESULTS_TSV="${OUT_DIR}/accuracy_results.tsv"

ARGS=(
    --varnova     "${VN_OUT}"
    --clinvar-gold "${CLINVAR_TRUTH}"
    --out-dir     "${OUT_DIR}"
    --results-tsv "${RESULTS_TSV}"
)
[[ -f "${AN_TSV}" ]]    && ARGS+=(--annovar "${AN_TSV}")
[[ -n "${VEP_OUT}" && -f "${VEP_OUT}" ]]   && ARGS+=(--vep    "${VEP_OUT}")
[[ -f "${SNPEFF_OUT}" ]] && ARGS+=(--snpeff "${SNPEFF_OUT}")

python3 "${PYTHON_SCRIPT}" "${ARGS[@]}" 2>&1 | tee "${REPORT}"

log ""
log "==================================================================="
log " Accuracy benchmark complete"
log "   Full report  : ${REPORT}"
log "   Results TSV  : ${RESULTS_TSV}"
log "==================================================================="
