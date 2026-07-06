#!/usr/bin/env bash
# =============================================================================
# Benchmark 2 — VarNova Scalability
#
# Demonstrates engineering scalability of VarNova across dataset sizes and
# thread counts. Only VarNova is benchmarked here.
#
# Dataset sizes (all real GIAB variants — no synthetic data):
#   1M   : first 1M variants from HG002 (testVCF/giab_scale/giab_1M.vcf)
#   10M  : first 10M from HG001+HG002+HG003 (testVCF/giab_scale/giab_10M.vcf)
#   28M  : all 7 GIAB samples merged (testVCF/giab/GIAB_all7_merged.vcf)
#   50M+ : requires 1000 Genomes download (see scalability/prepare_datasets.sh)
#
# Thread-scaling sub-study (on the 28M dataset):
#   Thread counts: 1, 2, 4, 8, 12, 16, 24
#
# Metrics: wall time, throughput (var/sec), peak RAM — mean ± SD (3 reps)
#
# Usage:
#   bash benchmark/scalability/run_scalability.sh [--out-dir DIR]
# =============================================================================

set -uo pipefail
source "$(dirname "$0")/../config.sh"

RUN_TAG="$(date +%Y%m%d_%H%M%S)"
OUT_DIR="${REPO_ROOT}/benchmark/results/scalability_${RUN_TAG}"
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
log " Benchmark 2 — VarNova Scalability"
log " Output : ${OUT_DIR}"
log " Threads: ${THREADS} (fixed for dataset-size study)"
log " Reps   : ${N_REPS}"
log "==================================================================="

require_file "${VARNOVA}"

# Prepare datasets if not already present
bash "$(dirname "$0")/prepare_datasets.sh" 2>/dev/null || true

# ── Part A: Dataset-size scaling (fixed 24 threads, 3 reps each) ──────────────
log ""
log "=== Part A: Dataset-size scaling ==="

SIZE_RAW="${OUT_DIR}/size_scaling_raw.tsv"
SIZE_SUMMARY="${OUT_DIR}/scalability.tsv"
echo -e "Dataset\tVariants\tRep\tWall_sec\tCPU_sec\tPeakRAM_MB\tVar_per_sec" \
    > "${SIZE_RAW}"

declare -A SCALE_VCFS
SCALE_VCFS[1M]="${SCALE_1M}"
SCALE_VCFS[10M]="${SCALE_10M}"
SCALE_VCFS[28M]="${SCALE_28M}"

# Add optional large-scale datasets if they exist
EXTRA_50M="${REPO_ROOT}/testVCF/giab_scale/giab_50M.vcf"
EXTRA_100M="${REPO_ROOT}/testVCF/giab_scale/giab_100M.vcf"
[[ -f "${EXTRA_50M}" ]]  && SCALE_VCFS[50M]="${EXTRA_50M}"
[[ -f "${EXTRA_100M}" ]] && SCALE_VCFS[100M]="${EXTRA_100M}"

DATASET_ORDER=(1M 10M 28M)
[[ -f "${EXTRA_50M}" ]]  && DATASET_ORDER+=(50M)
[[ -f "${EXTRA_100M}" ]] && DATASET_ORDER+=(100M)

for label in "${DATASET_ORDER[@]}"; do
    vcf="${SCALE_VCFS[$label]}"
    if [[ ! -f "${vcf}" ]]; then
        log "SKIP: ${label} dataset not found at ${vcf}"
        continue
    fi
    n=$(count_vcf "${vcf}")
    log "--- Dataset: ${label} (${n} variants) ---"

    for rep in $(seq 1 "${N_REPS}"); do
        log "  rep ${rep}/${N_REPS} ..."
        log_file="${OUT_DIR}/varnova_size_${label}_rep${rep}.log"
        read wall_sec cpu_sec peak_mb < <(timed_run "${log_file}" \
            "${VARNOVA}" table \
                --input "${vcf}" \
                --gene-db "${ANNOVAR_DB}/hg38_refGene.txt" \
                --threads "${THREADS}" \
                --out-dir /dev/null \
                2>/dev/null)
        vps=$(awk "BEGIN{printf \"%.0f\", ${n}/(${wall_sec}+0.001)}")
        echo -e "${label}\t${n}\t${rep}\t${wall_sec}\t${cpu_sec}\t${peak_mb}\t${vps}" \
            >> "${SIZE_RAW}"
        log "    wall=${wall_sec}s  RAM=${peak_mb}MB  var/s=${vps}"
    done
done

# ── Part B: Thread-scaling on 28M dataset ────────────────────────────────────
log ""
log "=== Part B: Thread-scaling (28M dataset) ==="

THREAD_RAW="${OUT_DIR}/thread_scaling_raw.tsv"
THREAD_SUMMARY="${OUT_DIR}/thread_scaling.tsv"
echo -e "Threads\tVariants\tRep\tWall_sec\tCPU_sec\tPeakRAM_MB\tVar_per_sec" \
    > "${THREAD_RAW}"

THREAD_COUNTS=(1 2 4 8 12 16 24)
vcf28="${SCALE_28M}"
n28=$(count_vcf "${vcf28}")

for T in "${THREAD_COUNTS[@]}"; do
    log "--- Threads: ${T} ---"
    for rep in $(seq 1 "${N_REPS}"); do
        log_file="${OUT_DIR}/varnova_t${T}_rep${rep}.log"
        read wall_sec cpu_sec peak_mb < <(timed_run "${log_file}" \
            "${VARNOVA}" table \
                --input "${vcf28}" \
                --gene-db "${ANNOVAR_DB}/hg38_refGene.txt" \
                --threads "${T}" \
                --out-dir /dev/null \
                2>/dev/null)
        vps=$(awk "BEGIN{printf \"%.0f\", ${n28}/(${wall_sec}+0.001)}")
        echo -e "${T}\t${n28}\t${rep}\t${wall_sec}\t${cpu_sec}\t${peak_mb}\t${vps}" \
            >> "${THREAD_RAW}"
        log "    t=${T} rep=${rep}: wall=${wall_sec}s  var/s=${vps}"
    done
done

# ── Summarise both parts ──────────────────────────────────────────────────────
python3 - "${SIZE_RAW}" "${SIZE_SUMMARY}" "${THREAD_RAW}" "${THREAD_SUMMARY}" <<'PYEOF'
import sys, csv, math
from collections import defaultdict

size_raw, size_out, thread_raw, thread_out = sys.argv[1:]

def mean(v): return sum(v)/len(v) if v else 0.0
def sd(v):
    if len(v) < 2: return 0.0
    m = mean(v)
    return math.sqrt(sum((x-m)**2 for x in v)/(len(v)-1))

# --- Size scaling summary ---
size_data = defaultdict(lambda: {"n": 0, "wall": [], "ram": []})
with open(size_raw) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        k = row["Dataset"]
        size_data[k]["n"] = int(row["Variants"])
        size_data[k]["wall"].append(float(row["Wall_sec"]))
        size_data[k]["ram"].append(float(row["PeakRAM_MB"]))

with open(size_out, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Dataset", "Variants", "N_reps",
                "Wall_mean_sec", "Wall_sd_sec",
                "Throughput_mean_vps", "Throughput_sd_vps",
                "PeakRAM_mean_MB", "PeakRAM_sd_MB"])
    for label in ["1M","10M","28M","50M","100M"]:
        d = size_data.get(label)
        if not d: continue
        n = d["n"]
        wm = mean(d["wall"])
        vps_vals = [n/(x+0.001) for x in d["wall"]]
        w.writerow([label, n, len(d["wall"]),
                    f"{wm:.3f}", f"{sd(d['wall']):.3f}",
                    f"{mean(vps_vals):.0f}", f"{sd(vps_vals):.0f}",
                    f"{mean(d['ram']):.1f}", f"{sd(d['ram']):.1f}"])

# --- Thread scaling summary ---
t_data = defaultdict(lambda: {"n": 0, "wall": [], "ram": []})
with open(thread_raw) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        k = int(row["Threads"])
        t_data[k]["n"] = int(row["Variants"])
        t_data[k]["wall"].append(float(row["Wall_sec"]))
        t_data[k]["ram"].append(float(row["PeakRAM_MB"]))

t1_wall = mean(t_data.get(1, {}).get("wall", [1.0]))

with open(thread_out, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Threads", "Variants", "N_reps",
                "Wall_mean_sec", "Wall_sd_sec",
                "Throughput_mean_vps", "Speedup", "Efficiency_pct",
                "PeakRAM_mean_MB"])
    for T in [1, 2, 4, 8, 12, 16, 24]:
        d = t_data.get(T)
        if not d: continue
        n = d["n"]
        wm = mean(d["wall"])
        speedup = t1_wall / wm if wm > 0 else 1.0
        eff = speedup / T * 100
        vps_vals = [n/(x+0.001) for x in d["wall"]]
        w.writerow([T, n, len(d["wall"]),
                    f"{wm:.3f}", f"{sd(d['wall']):.3f}",
                    f"{mean(vps_vals):.0f}", f"{speedup:.2f}", f"{eff:.1f}",
                    f"{mean(d['ram']):.1f}"])

print("Size scaling summary:")
import subprocess
subprocess.run(["column", "-t", "-s\t", size_out])
print("\nThread scaling summary:")
subprocess.run(["column", "-t", "-s\t", thread_out])
PYEOF

log ""
log "==================================================================="
log " Scalability benchmark complete"
log " Size scaling   : ${SIZE_SUMMARY}"
log " Thread scaling : ${THREAD_SUMMARY}"
log "==================================================================="
