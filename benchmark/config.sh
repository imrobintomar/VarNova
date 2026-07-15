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

# ── SnpEff + SnpSift ─────────────────────────────────────────────────────────
SNPEFF_JAR="/home/drprabudh/anaconda3/envs/snpeff/share/snpeff-5.2-3/snpEff.jar"
# GRCh38.mane.1.2.refseq = MANE select transcripts with RefSeq IDs — aligns
# gene models with VarNova + ANNOVAR (RefSeq-based). Download via:
#   bash benchmark/resolve_db_gaps.sh --skip-convert
# Falls back to GRCh38.p14 if not yet downloaded.
SNPEFF_DB="GRCh38.mane.1.2.refseq"
SNPSIFT_JAR="/home/drprabudh/anaconda3/envs/snpeff/share/snpsift-5.4.0c-0/SnpSift.jar"

# ── VarNova database cache ────────────────────────────────────────────────────
VNIDX_CACHE="${HOME}/varnova_db"

# ── Filter databases (ANNOVAR .txt sources — shared by VarNova + ANNOVAR) ─────
# All four variables below point to the same physical files, ensuring VarNova
# and ANNOVAR query identical data with identical versions.
# VarNova uses --cache-dir ${VNIDX_CACHE} to load .vnidx instead of raw .txt.
# Run benchmark/convert_databases.sh once to build the .vnidx files.
#
# Gene model: VarNova + ANNOVAR use NCBI RefSeq (hg38_refGene.txt).
#             VEP uses Ensembl v115 cache (no RefSeq cache downloaded).
#             SnpEff uses Ensembl via GRCh38.p14 — gene model differs from RefSeq.
#             This is a known limitation documented here; it reflects each tool's
#             standard operating mode.
#
# gnomAD: VarNova + ANNOVAR use gnomAD v4.1.1 exome (hg38_gnomad411_exome.txt).
#         VEP uses gnomAD embedded in v115 cache (--af_gnomade).
#         SnpEff+SnpSift uses GNOMAD_V2_VCF below (v2.1 liftover) — the only
#         VCF-format gnomAD available locally; noted as a version limitation.
#
# ClinVar: VarNova + ANNOVAR use June 2026 release.
#          VEP uses ClinVar embedded in v115 cache (~2023 vintage).
#          SnpEff: no ClinVar lookup.
FILTER_AVSNP151="${ANNOVAR_DB}/hg38_avsnp151.txt"
FILTER_GNOMAD411_EXOME="${ANNOVAR_DB}/hg38_gnomad411_exome.txt"
FILTER_GNOMAD41_GENOME="${ANNOVAR_DB}/hg38_gnomad41_genome.txt"
FILTER_CLINVAR="${ANNOVAR_DB}/hg38_clinvar_20260606.txt"
FILTER_DBNSFP="${ANNOVAR_DB}/hg38_dbnsfp47a.txt"

# gnomAD v2.1 genome liftover VCF (GATK Mutect2 resource, 2017 b37→GRCh38).
# NOT gnomAD v4 — kept as fallback only.
# VarNova and ANNOVAR use FILTER_GNOMAD411_EXOME (v4.1.1) instead.
# SnpSift uses VCFDB_GNOMAD411_EXOME below after resolve_db_gaps.sh runs.
FILTER_GNOMAD_V2_VCF="${VNIDX_CACHE}/gnomad_af_only.hg38.vcf.gz"

# ── Resolved parity databases (built by benchmark/resolve_db_gaps.sh) ─────────
# These VCFs ensure SnpSift and VEP --custom use the same data as VarNova/ANNOVAR.
# All files created in ${VNIDX_CACHE}/vcf/ by annovar_to_vcf.py.
VCF_DB_DIR="${VNIDX_CACHE}/vcf"
VCFDB_GNOMAD411_EXOME="${VCF_DB_DIR}/gnomad411_exome.vcf.gz"   # gnomAD v4.1.1 exome
VCFDB_CLINVAR="${VCF_DB_DIR}/clinvar_20260606.vcf.gz"           # ClinVar June 2026
VCFDB_DBNSFP="${VCF_DB_DIR}/dbnsfp47a.vcf.gz"                  # SIFT/PP2/REVEL/CADD

# VEP species name after RefSeq cache download (resolve_db_gaps.sh Gap 1a)
VEP_REFSEQ_SPECIES="homo_sapiens_refseq"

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
# Override via env: GIAB_MERGED=/path/to/smoke.vcf bash run_performance.sh
GIAB_MERGED="${GIAB_MERGED:-${GIAB_DIR}/GIAB_all7_merged.vcf}"

# Scalability subsets (created by scalability/prepare_datasets.sh)
SCALE_DIR="${REPO_ROOT}/testVCF/giab_scale"
SCALE_1M="${SCALE_DIR}/giab_1M.vcf"
SCALE_10M="${SCALE_DIR}/giab_10M.vcf"
SCALE_28M="${GIAB_MERGED}"

# ── ClinVar gold-standard (biological validation) ─────────────────────────────
CLINVAR_VCF="${REPO_ROOT}/testVCF/clinvar_gold/clinvar_gold.vcf"
CLINVAR_TRUTH="${REPO_ROOT}/testVCF/clinvar_gold/clinvar_gold_truth.tsv"

# ── Number of independent benchmark replicates ────────────────────────────────
# Override via env: N_REPS=1 bash run_performance.sh
N_REPS="${N_REPS:-3}"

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

# Recursively collect all PIDs in the process subtree rooted at $1.
_proc_tree_pids() {
    echo "$1"
    pgrep -P "$1" 2>/dev/null | while read -r child; do _proc_tree_pids "$child"; done
}

# Run a command, write stdout+stderr to $log_file, return wall/cpu/peak-RAM.
# Outputs: wall_sec cpu_sec peak_mb  (TAB-separated) to stdout.
#
# RAM is measured by polling the entire process subtree every 200 ms and
# recording the maximum observed sum-of-RSS. This correctly captures JVM
# grandchildren spawned by conda run or bash -c pipelines, which
# /usr/bin/time -v cannot see (it only measures its direct child).
# CPU time is still extracted from /usr/bin/time -v (direct child only;
# accurate for single-process tools, best-effort for piped pipelines).
timed_run() {
    local log_file="$1"; shift
    local tmptime
    tmptime=$(mktemp)

    local t0 t1
    t0=$(date +%s%3N)

    # Launch command; /usr/bin/time -v kept for CPU time side-channel
    /usr/bin/time -v "$@" >"${log_file}" 2>"${tmptime}" &
    local root_pid=$!

    # Poll process-tree PSS every 200 ms.
    # PSS (Proportional Set Size, /proc/<pid>/smaps_rollup) divides shared
    # memory-mapped pages proportionally across all processes that map them,
    # so summing PSS across a process tree gives the true system cost without
    # double-counting shared DB pages in multi-process tools (ANNOVAR, VEP).
    # For single-process tools (VarNova) PSS ≈ VmRSS.
    local max_kb=0
    while kill -0 "${root_pid}" 2>/dev/null; do
        local tree_kb=0
        while read -r p; do
            local pss
            pss=$(awk '/^Pss:/{print $2; exit}' /proc/"${p}"/smaps_rollup 2>/dev/null || echo 0)
            tree_kb=$(( tree_kb + pss ))
        done < <(_proc_tree_pids "${root_pid}")
        (( tree_kb > max_kb )) && max_kb=${tree_kb}
        sleep 0.2
    done
    wait "${root_pid}" || true
    t1=$(date +%s%3N)

    cat "${tmptime}" >> "${log_file}"

    local wall_ms wall_sec cpu_sec peak_mb
    wall_ms=$(( t1 - t0 ))
    wall_sec=$(awk "BEGIN{printf \"%.3f\", ${wall_ms}/1000}")
    cpu_sec=$(grep -oP '(?<=User time \(seconds\): )\S+' "${tmptime}" | tail -1)
    cpu_sec="${cpu_sec:-.}"
    peak_mb=$(awk "BEGIN{printf \"%.1f\", ${max_kb}/1024}")

    rm -f "${tmptime}"
    echo -e "${wall_sec}\t${cpu_sec}\t${peak_mb}"
}
