#!/usr/bin/env bash
# =============================================================================
# VarNova Benchmark — Central Configuration
# Source this file from every sub-benchmark script.
# All paths, thread counts, and dataset references live here.
# =============================================================================

# ── Repository root ───────────────────────────────────────────────────────────
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# ── Thread count (24 = practical optimum from VarNova scalability study) ──────
THREADS=24

# ── VarNova binary ────────────────────────────────────────────────────────────
VARNOVA="${REPO_ROOT}/target/release/varnova"

# ── ANNOVAR ───────────────────────────────────────────────────────────────────
ANNOVAR_DIR="/media/drprabudh/m1/annovar2025/annovar"
ANNOVAR_DB="${ANNOVAR_DIR}/humandb"
ANNOVAR_PL="${ANNOVAR_DIR}/annotate_variation.pl"
ANNOVAR_TABLE_PL="${ANNOVAR_DIR}/table_annovar.pl"
ANNOVAR_CONVERT_PL="${ANNOVAR_DIR}/convert2annovar.pl"

# ── VEP ───────────────────────────────────────────────────────────────────────
VEP_CACHE="/media/drprabudh/m1/vep_cache"
VEP_CMD="conda run -n vep vep"

# ── SnpEff ────────────────────────────────────────────────────────────────────
SNPEFF_JAR="/home/drprabudh/anaconda3/envs/snpeff/share/snpeff-5.2-3/snpEff.jar"
SNPEFF_CMD="conda run -n snpeff java -Xmx32g -jar ${SNPEFF_JAR}"
SNPEFF_DB="GRCh38.99"

# ── VarNova database cache ────────────────────────────────────────────────────
VNIDX_CACHE="${HOME}/varnova_db"

# ── GIAB VCF paths (real benchmark callsets, v4.2.1, GRCh38) ─────────────────
GIAB_DIR="${REPO_ROOT}/testVCF/giab"
GIAB_HG001="${GIAB_DIR}/HG001_GRCh38_full.vcf"
GIAB_HG002="${GIAB_DIR}/HG002_GRCh38_highconf_full.vcf"
GIAB_HG003="${GIAB_DIR}/HG003_GRCh38_full.vcf"
GIAB_HG004="${GIAB_DIR}/HG004_GRCh38_full.vcf"
GIAB_HG005="${GIAB_DIR}/HG005_GRCh38_full.vcf"
GIAB_HG006="${GIAB_DIR}/HG006_GRCh38_full.vcf"
GIAB_HG007="${GIAB_DIR}/HG007_GRCh38_full.vcf"

GIAB_SAMPLES=(HG001 HG002 HG003 HG004 HG005 HG006 HG007)
declare -A GIAB_VCF
GIAB_VCF[HG001]="${GIAB_HG001}"
GIAB_VCF[HG002]="${GIAB_HG002}"
GIAB_VCF[HG003]="${GIAB_HG003}"
GIAB_VCF[HG004]="${GIAB_HG004}"
GIAB_VCF[HG005]="${GIAB_HG005}"
GIAB_VCF[HG006]="${GIAB_HG006}"
GIAB_VCF[HG007]="${GIAB_HG007}"

# Merged GIAB VCF (all 7 samples concatenated, created by prepare_datasets.sh)
GIAB_MERGED="${GIAB_DIR}/GIAB_all7_merged.vcf"

# Scalability subsets (created by scalability/prepare_datasets.sh)
SCALE_DIR="${REPO_ROOT}/testVCF/giab_scale"
SCALE_1M="${SCALE_DIR}/giab_1M.vcf"
SCALE_10M="${SCALE_DIR}/giab_10M.vcf"
SCALE_28M="${GIAB_MERGED}"

# ── ClinVar gold-standard (biological validation) ─────────────────────────────
CLINVAR_VCF="${REPO_ROOT}/testVCF/clinvar_gold/clinvar_gold.vcf"
CLINVAR_TRUTH="${REPO_ROOT}/testVCF/clinvar_gold/clinvar_gold_truth.tsv"

# ── Number of independent benchmark replicates ────────────────────────────────
N_REPS=3

# ── Python helper scripts ─────────────────────────────────────────────────────
COLLECT_METADATA_PY="${REPO_ROOT}/benchmark/metadata/collect_metadata.py"
COMPUTE_ACCURACY_PY="${REPO_ROOT}/benchmark/accuracy/compute_accuracy.py"
GENERATE_TABLES_PY="${REPO_ROOT}/benchmark/tables/generate_tables.py"

# ── Shared utility functions ──────────────────────────────────────────────────

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" >&2; }

die() { log "FATAL: $*"; exit 1; }

require_file() {
    [[ -f "$1" ]] || die "Required file not found: $1"
}

require_cmd() {
    command -v "$1" &>/dev/null || die "Required command not found: $1"
}

# Count non-header lines in a VCF
count_vcf() {
    grep -cv "^#" "$1" 2>/dev/null || echo 0
}

# Run a command under /usr/bin/time -v; write stdout+stderr to $log_file
# Outputs: wall_sec cpu_sec peak_mb to stdout as TAB-separated line
timed_run() {
    local log_file="$1"; shift
    local tmptime
    tmptime=$(mktemp)

    # wall clock via shell (millisecond precision)
    local t0 t1 wall_ms
    t0=$(date +%s%3N)
    /usr/bin/time -v "$@" >"${log_file}" 2>"${tmptime}" || true
    t1=$(date +%s%3N)

    # append /usr/bin/time output to log
    cat "${tmptime}" >> "${log_file}"

    wall_ms=$(( t1 - t0 ))
    local wall_sec cpu_sec peak_mb
    wall_sec=$(awk "BEGIN{printf \"%.3f\", ${wall_ms}/1000}")
    cpu_sec=$(grep -oP '(?<=User time \(seconds\): )\S+' "${tmptime}" | tail -1)
    cpu_sec="${cpu_sec:-.}"
    local peak_kb
    peak_kb=$(grep -oP '(?<=Maximum resident set size \(kbytes\): )\S+' "${tmptime}" | tail -1)
    peak_mb=$(awk "BEGIN{printf \"%.1f\", ${peak_kb:-0}/1024}" 2>/dev/null)

    rm -f "${tmptime}"
    echo -e "${wall_sec}\t${cpu_sec}\t${peak_mb}"
}

# Compute mean and SD from a list of numbers (one per line)
mean_sd() {
    python3 - "$@" <<'EOF'
import sys, math
vals = [float(x) for x in sys.argv[1:]]
n = len(vals)
if n == 0:
    print(".\t.")
elif n == 1:
    print(f"{vals[0]:.3f}\t0.000")
else:
    m = sum(vals) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in vals) / (n - 1))
    print(f"{m:.3f}\t{sd:.3f}")
EOF
}
