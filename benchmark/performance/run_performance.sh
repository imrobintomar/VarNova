#!/usr/bin/env bash
# =============================================================================
# Benchmark 1 — Computational Performance
#
# Compares VarNova vs ANNOVAR vs Ensembl VEP vs SnpEff on:
#   • Wall time (mean ± SD across 3 independent replicates)
#   • Throughput (variants/sec)
#   • Peak RAM (mean ± SD)
#   • CPU utilization
#   • Speedup relative to each comparator
#
# Dataset : All 7 GIAB benchmark VCFs merged (~28M real variants, GRCh38 v4.2.1)
# Mode    : Gene annotation only — the only mode that is directly comparable
#           across all four tools without requiring additional databases
# Threads : 24 (practical optimum from VarNova's own scalability study)
# Reps    : 3 independent runs per tool
#
# NOTE: ANNOVAR, VEP, and SnpEff are NOT treated as ground truth.
#       This benchmark measures computational efficiency only.
#       Biological accuracy is evaluated separately in benchmark/giab/ and
#       benchmark/clinvar/.
#
# Usage:
#   bash benchmark/performance/run_performance.sh [--out-dir DIR]
# =============================================================================

set -uo pipefail
source "$(dirname "$0")/../config.sh"

# ── Output directory ──────────────────────────────────────────────────────────
RUN_TAG="$(date +%Y%m%d_%H%M%S)"
OUT_DIR="${REPO_ROOT}/benchmark/results/performance_${RUN_TAG}"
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
log " Benchmark 1 — Computational Performance"
log " Output : ${OUT_DIR}"
log " Threads: ${THREADS}"
log " Reps   : ${N_REPS}"
log "==================================================================="

# ── Prerequisites ─────────────────────────────────────────────────────────────
require_file "${VARNOVA}"
require_file "${ANNOVAR_PL}"
require_file "${GIAB_MERGED}"

N_VARIANTS=$(count_vcf "${GIAB_MERGED}")
log "Input: ${GIAB_MERGED} (${N_VARIANTS} variants)"

# ── Collect software versions (written once) ──────────────────────────────────
python3 "${COLLECT_METADATA_PY}" \
    --out-dir "${OUT_DIR}" \
    --dataset "GIAB_all7_merged" \
    --n-variants "${N_VARIANTS}" \
    --threads "${THREADS}" \
    --benchmark "performance" \
    2>/dev/null || true

# ── Result header ─────────────────────────────────────────────────────────────
RAW_TSV="${OUT_DIR}/raw_replicates.tsv"
SUMMARY_TSV="${OUT_DIR}/performance_summary.tsv"

echo -e "Tool\tRep\tVariants\tWall_sec\tCPU_sec\tPeakRAM_MB\tVar_per_sec" \
    > "${RAW_TSV}"

# ── Helper: run one replicate, append to RAW_TSV ─────────────────────────────
run_rep() {
    local tool="$1"
    local rep="$2"
    local log_file="${OUT_DIR}/${tool}_rep${rep}.log"
    shift 2

    log "  [${tool}] replicate ${rep}/${N_REPS} ..."
    read wall_sec cpu_sec peak_mb < <(timed_run "${log_file}" "$@")
    local vps
    vps=$(awk "BEGIN{printf \"%.0f\", ${N_VARIANTS}/(${wall_sec}+0.001)}")
    echo -e "${tool}\t${rep}\t${N_VARIANTS}\t${wall_sec}\t${cpu_sec}\t${peak_mb}\t${vps}" \
        >> "${RAW_TSV}"
    log "    wall=${wall_sec}s  RAM=${peak_mb}MB  var/s=${vps}"
}

# ── VarNova ───────────────────────────────────────────────────────────────────
log ""
log "--- VarNova (${N_REPS} reps) ---"
for rep in $(seq 1 "${N_REPS}"); do
    run_rep "VarNova" "${rep}" \
        "${VARNOVA}" table \
            --input "${GIAB_MERGED}" \
            --gene-db "${ANNOVAR_DB}/hg38_refGene.txt" \
            --threads "${THREADS}" \
            -o "${OUT_DIR}/varnova_rep${rep}.tsv"
done

# ── ANNOVAR ───────────────────────────────────────────────────────────────────
log ""
log "--- ANNOVAR (convert once, then ${N_REPS} reps) ---"
ANNOVAR_INPUT="${OUT_DIR}/annovar_input.avinput"
if [[ ! -f "${ANNOVAR_INPUT}" ]]; then
    log "  Converting VCF → avinput (~10 min for 28M variants) ..."
    # Do NOT use -includeinfo: we only need 5-column avinput for gene annotation,
    # and -includeinfo inflates the file 10× and may cause conversion errors.
    perl "${ANNOVAR_CONVERT_PL}" \
        -format vcf4 "${GIAB_MERGED}" \
        -outfile "${OUT_DIR}/annovar_input" \
        2>"${OUT_DIR}/annovar_convert.log"

    # ANNOVAR may use a slightly different output filename — find it robustly
    if [[ ! -f "${ANNOVAR_INPUT}" ]]; then
        FOUND=$(ls "${OUT_DIR}"/annovar_input*.avinput "${OUT_DIR}"/annovar_input \
                2>/dev/null | head -1 || echo "")
        if [[ -n "${FOUND}" && -f "${FOUND}" ]]; then
            log "  Located ANNOVAR input at: ${FOUND}"
            ANNOVAR_INPUT="${FOUND}"
        else
            log "  ANNOVAR convert log (last 20 lines):" >&2
            tail -20 "${OUT_DIR}/annovar_convert.log" >&2
            die "ANNOVAR conversion produced no output — check ${OUT_DIR}/annovar_convert.log"
        fi
    fi
    log "  ANNOVAR input: ${ANNOVAR_INPUT} ($(wc -l < "${ANNOVAR_INPUT}") lines)"
fi

for rep in $(seq 1 "${N_REPS}"); do
    run_rep "ANNOVAR" "${rep}" \
        perl "${ANNOVAR_PL}" \
            -geneanno -buildver hg38 -dbtype refGene \
            -outfile "${OUT_DIR}/annovar_out_rep${rep}" \
            "${ANNOVAR_INPUT}" "${ANNOVAR_DB}"
done

# ── Ensembl VEP ───────────────────────────────────────────────────────────────
log ""
log "--- Ensembl VEP (${N_REPS} reps) ---"
for rep in $(seq 1 "${N_REPS}"); do
    rm -f "${OUT_DIR}/vep_rep${rep}.vcf"
    run_rep "VEP" "${rep}" \
        conda run -n vep vep \
            --input_file  "${GIAB_MERGED}" \
            --output_file "${OUT_DIR}/vep_rep${rep}.vcf" \
            --format vcf --vcf --offline \
            --fork "${THREADS}" \
            --cache --dir_cache "${VEP_CACHE}" \
            --assembly GRCh38 \
            --no_stats --force_overwrite
done

# ── SnpEff ────────────────────────────────────────────────────────────────────
# SnpEff writes annotated VCF to stdout; timed_run captures this to the log file.
# Do NOT pass -o (that flag sets output format, not output path).
log ""
log "--- SnpEff (${N_REPS} reps) ---"
for rep in $(seq 1 "${N_REPS}"); do
    run_rep "SnpEff" "${rep}" \
        conda run -n snpeff \
            java -Xmx32g -jar "${SNPEFF_JAR}" \
            ann "${SNPEFF_DB}" -noStats -noLog \
            "${GIAB_MERGED}"
done

# ── Summarise: mean ± SD per tool ─────────────────────────────────────────────
log ""
log "--- Computing statistics ---"
python3 - "${RAW_TSV}" "${SUMMARY_TSV}" "${N_VARIANTS}" <<'PYEOF'
import sys, csv, math
from collections import defaultdict

raw_tsv, out_tsv, n_var_str = sys.argv[1], sys.argv[2], int(sys.argv[3])

data = defaultdict(lambda: {"wall": [], "cpu": [], "ram": []})
with open(raw_tsv) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        t = row["Tool"]
        data[t]["wall"].append(float(row["Wall_sec"]))
        data[t]["cpu"].append(float(row["CPU_sec"]) if row["CPU_sec"] != "." else 0.0)
        data[t]["ram"].append(float(row["PeakRAM_MB"]))

def mean(v): return sum(v) / len(v) if v else 0.0
def sd(v):
    if len(v) < 2: return 0.0
    m = mean(v)
    return math.sqrt(sum((x - m)**2 for x in v) / (len(v) - 1))

tool_order = ["VarNova", "ANNOVAR", "VEP", "SnpEff"]
varnova_wall = mean(data.get("VarNova", {}).get("wall", [1.0]))

rows = []
for tool in tool_order:
    d = data.get(tool)
    if not d:
        continue
    w = mean(d["wall"])
    vps = n_var_str / w if w > 0 else 0
    speedup = w / varnova_wall if varnova_wall > 0 else 1.0
    rows.append({
        "Tool": tool,
        "N_reps": len(d["wall"]),
        "Variants": n_var_str,
        "Wall_mean_sec": f"{w:.3f}",
        "Wall_sd_sec": f"{sd(d['wall']):.3f}",
        "CPU_mean_sec": f"{mean(d['cpu']):.1f}",
        "PeakRAM_mean_MB": f"{mean(d['ram']):.1f}",
        "PeakRAM_sd_MB": f"{sd(d['ram']):.1f}",
        "Var_per_sec": f"{vps:.0f}",
        "Speedup_vs_VarNova": f"{speedup:.2f}x" if tool != "VarNova" else "1.00x",
    })

with open(out_tsv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

print("Tool\tMean_wall\tSD_wall\tMean_RAM\tVar/s\tSpeedup")
for r in rows:
    print(f"{r['Tool']}\t{r['Wall_mean_sec']}s\t±{r['Wall_sd_sec']}s\t"
          f"{r['PeakRAM_mean_MB']}MB\t{r['Var_per_sec']}\t{r['Speedup_vs_VarNova']}")
PYEOF

# ── Final report ──────────────────────────────────────────────────────────────
log ""
log "==================================================================="
log " Performance benchmark complete"
log " Summary : ${SUMMARY_TSV}"
log " Raw     : ${RAW_TSV}"
log " Logs    : ${OUT_DIR}/<tool>_rep<N>.log"
log "==================================================================="
