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
# Mode    : Full pipeline — gene annotation + filter DBs.
#           VarNova + ANNOVAR: same files, same versions (RefSeq gene model,
#             gnomAD v4.1.1 exome, avsnp151, ClinVar 2026-06, dbNSFP 4.7a).
#           VEP: Ensembl v115 cache + --af_gnomade + --custom ClinVar + dbNSFP.
#                Falls back to Ensembl gene model until RefSeq cache downloads.
#           SnpEff: GRCh38.mane.1.2.refseq (MANE+RefSeq) + SnpSift gnomAD
#                   v4.1.1 exome + ClinVar + dbNSFP via parity VCFs.
#           Gene model differences documented in config.sh.
# Threads : 24 (practical optimum from VarNova's own scalability study)
# Reps    : 3 independent runs per tool
#
# NOTE: ANNOVAR, VEP, and SnpEff are NOT treated as ground truth.
#       This benchmark measures computational efficiency only.
#       Biological accuracy is evaluated separately in benchmark/giab/ and
#       benchmark/clinvar/.
#
# Filter DB setup: run benchmark/convert_databases.sh once to build .vnidx
# files in ${VNIDX_CACHE} before running this benchmark.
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
# Set VARNOVA_ONLY=1 to benchmark VarNova alone (skip ANNOVAR, VEP, SnpEff).
VARNOVA_ONLY="${VARNOVA_ONLY:-0}"

require_file "${VARNOVA}"
if [[ "${VARNOVA_ONLY}" != "1" ]]; then
    require_file "${ANNOVAR_TABLE_PL}"
    require_file "${ANNOVAR_CONVERT_PL}"
fi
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
# $1=tool $2=rep $3=expected_output (file that must exist and be non-empty after run)
# remaining args = command to execute
run_rep() {
    local tool="$1"
    local rep="$2"
    local expected_out="$3"
    local log_file="${OUT_DIR}/${tool}_rep${rep}.log"
    shift 3

    log "  [${tool}] replicate ${rep}/${N_REPS} ..."
    read -r wall_sec cpu_sec peak_mb < <(timed_run "${log_file}" "$@")
    local vps
    vps=$(awk "BEGIN{printf \"%.0f\", ${N_VARIANTS}/(${wall_sec}+0.001)}")

    # Validate output was produced — a crash under set +e still reaches here
    if [[ -n "${expected_out}" && ( ! -f "${expected_out}" || ! -s "${expected_out}" ) ]]; then
        log "  ERROR: [${tool}] rep ${rep} produced no output at ${expected_out}"
        log "         Check ${log_file} for details. Skipping TSV entry."
        return 1
    fi

    echo -e "${tool}\t${rep}\t${N_VARIANTS}\t${wall_sec}\t${cpu_sec}\t${peak_mb}\t${vps}" \
        >> "${RAW_TSV}"
    log "    wall=${wall_sec}s  RAM=${peak_mb}MB  var/s=${vps}"
}

# ── VarNova ───────────────────────────────────────────────────────────────────
# Full pipeline: gene + gnomAD + avsnp151 + ClinVar + dbNSFP
# --cache-dir lets VarNova load .vnidx files instead of raw .txt (RAM: ~500 MB)
# Run benchmark/convert_databases.sh first to build the .vnidx files.
log ""
log "--- VarNova (${N_REPS} reps, full pipeline with filter DBs) ---"

# Verify filter DBs exist before starting
# NOTE: FILTER_GNOMAD_V2_VCF is intentionally NOT used here — it is gnomAD v2.1
# (2017 GATK liftover), which conflicts with FILTER_GNOMAD411_EXOME (v4.1.1).
# VarNova uses gnomAD v4.1.1 exome to match ANNOVAR exactly.
for _db in "${FILTER_AVSNP151}" "${FILTER_GNOMAD411_EXOME}" "${FILTER_CLINVAR}" "${FILTER_DBNSFP}"; do
    require_file "${_db}"
done

for rep in $(seq 1 "${N_REPS}"); do
    run_rep "VarNova" "${rep}" "${OUT_DIR}/varnova_rep${rep}.tsv" \
        "${VARNOVA}" table \
            --input   "${GIAB_MERGED}" \
            --gene-db "${ANNOVAR_DB}/hg38_refGene.txt" \
            --filter-db "${FILTER_AVSNP151}" \
            --filter-db "${FILTER_GNOMAD411_EXOME}" \
            --filter-db "${FILTER_CLINVAR}" \
            --filter-db "${FILTER_DBNSFP}" \
            --cache-dir "${VNIDX_CACHE}" \
            --threads "${THREADS}" \
            -o "${OUT_DIR}/varnova_rep${rep}.tsv"
done

# ── ANNOVAR ───────────────────────────────────────────────────────────────────
# Full pipeline via table_annovar.pl: refGene + avsnp151 + gnomad411_exome + clinvar + dbnsfp
if [[ "${VARNOVA_ONLY}" == "1" ]]; then
    log "VARNOVA_ONLY=1 — skipping ANNOVAR, VEP, SnpEff."
else
#
# Timing methodology: convert2annovar.pl is a mandatory pre-processing step that
# every ANNOVAR user must run. Its wall time is measured once and added to rep 1
# so the reported wall time reflects the true end-to-end ANNOVAR pipeline cost.
# Reps 2+ time annotation only (convert output is reused), giving a fair upper
# bound when reporting mean ± SD for the annotation stage alone.
log ""
log "--- ANNOVAR (convert + ${N_REPS} annotation reps, full pipeline) ---"
ANNOVAR_INPUT="${OUT_DIR}/annovar_input.avinput"
ANNOVAR_CONVERT_SEC=0
if [[ ! -f "${ANNOVAR_INPUT}" ]]; then
    log "  Converting VCF → avinput ..."
    _t0_conv=$(date +%s%3N)
    perl "${ANNOVAR_CONVERT_PL}" \
        -format vcf4 "${GIAB_MERGED}" \
        -outfile "${OUT_DIR}/annovar_input" \
        2>"${OUT_DIR}/annovar_convert.log"
    _t1_conv=$(date +%s%3N)
    ANNOVAR_CONVERT_SEC=$(awk "BEGIN{printf \"%.3f\", $((${_t1_conv}-${_t0_conv}))/1000}")

    if [[ ! -f "${ANNOVAR_INPUT}" ]]; then
        FOUND=$(ls "${OUT_DIR}"/annovar_input*.avinput "${OUT_DIR}"/annovar_input \
                2>/dev/null | head -1 || echo "")
        if [[ -n "${FOUND}" && -f "${FOUND}" ]]; then
            log "  Located ANNOVAR input at: ${FOUND}"
            ANNOVAR_INPUT="${FOUND}"
        else
            tail -20 "${OUT_DIR}/annovar_convert.log" >&2
            die "ANNOVAR conversion produced no output — check ${OUT_DIR}/annovar_convert.log"
        fi
    fi
    log "  ANNOVAR input: ${ANNOVAR_INPUT} ($(wc -l < "${ANNOVAR_INPUT}") lines)"
    log "  Conversion wall time: ${ANNOVAR_CONVERT_SEC}s (included in rep 1 total)"
fi

for rep in $(seq 1 "${N_REPS}"); do
    _ann_out="${OUT_DIR}/annovar_out_rep${rep}.hg38_multianno.txt"
    # Capture annotation-only wall/cpu/ram
    read -r ann_wall ann_cpu ann_ram < <(
        log "  [ANNOVAR] replicate ${rep}/${N_REPS} (annotation) ..."
        _log="${OUT_DIR}/ANNOVAR_rep${rep}.log"
        timed_run "${_log}" \
            perl "${ANNOVAR_TABLE_PL}" \
                "${ANNOVAR_INPUT}" "${ANNOVAR_DB}" \
                -buildver hg38 \
                -out "${OUT_DIR}/annovar_out_rep${rep}" \
                -remove \
                -protocol refGene,avsnp151,gnomad411_exome,clinvar_20260606,dbnsfp47a \
                -operation g,f,f,f,f \
                -nastring . \
                -otherinfo \
                -thread "${THREADS}"
    )

    if [[ -n "${_ann_out}" && ( ! -f "${_ann_out}" || ! -s "${_ann_out}" ) ]]; then
        log "  ERROR: [ANNOVAR] rep ${rep} produced no output. Check ${OUT_DIR}/ANNOVAR_rep${rep}.log"
        continue
    fi

    # Rep 1: add conversion time to wall and report total pipeline cost
    local_wall="${ann_wall}"
    if [[ "${rep}" -eq 1 && "${ANNOVAR_CONVERT_SEC}" != "0" ]]; then
        local_wall=$(awk "BEGIN{printf \"%.3f\", ${ann_wall}+${ANNOVAR_CONVERT_SEC}}")
        log "  [ANNOVAR] rep 1 total (convert + annotate): wall=${local_wall}s  (annotate=${ann_wall}s + convert=${ANNOVAR_CONVERT_SEC}s)"
    fi

    local_vps=$(awk "BEGIN{printf \"%.0f\", ${N_VARIANTS}/(${local_wall}+0.001)}")
    echo -e "ANNOVAR\t${rep}\t${N_VARIANTS}\t${local_wall}\t${ann_cpu}\t${ann_ram}\t${local_vps}" >> "${RAW_TSV}"
    log "    wall=${local_wall}s  RAM=${ann_ram}MB  var/s=${local_vps}"
done

# ── Ensembl VEP ───────────────────────────────────────────────────────────────
# Gene model: RefSeq (homo_sapiens_refseq cache) matches VarNova + ANNOVAR.
#             Requires: bash benchmark/resolve_db_gaps.sh --skip-convert
#             Falls back to Ensembl if RefSeq cache absent (logs a warning).
# Filter DBs: gnomAD AF (--af_gnomade from cache) + ClinVar + dbNSFP via
#             --custom using the VCFs built by resolve_db_gaps.sh.
log ""
log "--- VEP (${N_REPS} reps, RefSeq gene model + gnomAD + ClinVar + dbNSFP) ---"

# Detect whether RefSeq cache is available; fall back to Ensembl if not
if [[ -d "${VEP_CACHE}/${VEP_REFSEQ_SPECIES}" ]]; then
    VEP_SPECIES_FLAGS="--species homo_sapiens --refseq"
    log "  Using RefSeq cache (homo_sapiens_refseq)"
else
    VEP_SPECIES_FLAGS=""
    log "  WARNING: RefSeq cache not found — using Ensembl (gene model mismatch)."
    log "  Run: bash benchmark/resolve_db_gaps.sh --skip-convert  to fix."
fi

# Detect whether parity VCF DBs are available; use --custom only if present
VEP_CUSTOM_FLAGS=""
if [[ -f "${VCFDB_CLINVAR}" ]]; then
    VEP_CUSTOM_FLAGS+=" --custom ${VCFDB_CLINVAR},ClinVar,vcf,exact,0,CLNSIG,CLNDN,CLNREVSTAT"
else
    log "  WARNING: ClinVar VCF not found — run resolve_db_gaps.sh to build."
fi
if [[ -f "${VCFDB_DBNSFP}" ]]; then
    VEP_CUSTOM_FLAGS+=" --custom ${VCFDB_DBNSFP},dbNSFP,vcf,exact,0,SIFT_score,PP2_HDIV,REVEL,CADD_phred"
else
    log "  WARNING: dbNSFP VCF not found — run resolve_db_gaps.sh to build."
fi

# Use the conda-env VEP binary directly so timed_run's process-tree RAM monitor
# measures VEP, not the conda run wrapper. PATH is set to the env's bin so
# `#!/usr/bin/env perl` resolves to the conda Perl, which has all VEP modules
# in its default @INC — no explicit PERL5LIB needed.
VEP_ENV_BIN="${HOME}/anaconda3/envs/vep/bin"
VEP_BIN="${VEP_ENV_BIN}/vep"
require_file "${VEP_BIN}"

for rep in $(seq 1 "${N_REPS}"); do
    rm -f "${OUT_DIR}/vep_rep${rep}.vcf"
    run_rep "VEP" "${rep}" "${OUT_DIR}/vep_rep${rep}.vcf" \
        env PATH="${VEP_ENV_BIN}:${PATH}" \
        "${VEP_BIN}" \
            --input_file  "${GIAB_MERGED}" \
            --output_file "${OUT_DIR}/vep_rep${rep}.vcf" \
            --format vcf --vcf --offline \
            --fork "${THREADS}" \
            --cache --dir_cache "${VEP_CACHE}" \
            --assembly GRCh38 \
            ${VEP_SPECIES_FLAGS} \
            --use_given_ref \
            --af_gnomade \
            --check_existing \
            ${VEP_CUSTOM_FLAGS} \
            --no_stats --force_overwrite
done

# ── SnpEff + SnpSift ─────────────────────────────────────────────────────────
# Gene model: GRCh38.mane.1.2.refseq (MANE select, RefSeq IDs) — matches
#             VarNova + ANNOVAR RefSeq gene models after resolve_db_gaps.sh.
#             Falls back to GRCh38.p14 if MANE RefSeq DB not yet downloaded.
# Filter DBs: gnomAD v4.1.1 exome + ClinVar June 2026 via SnpSift annotate,
#             using the VCFs built by resolve_db_gaps.sh.
#             Falls back to gnomAD v2.1 VCF if parity VCFs not yet built.
log ""
log "--- SnpEff + SnpSift (${N_REPS} reps) ---"
require_file "${SNPEFF_JAR}"
require_file "${SNPSIFT_JAR}"

# Use the conda-env Java directly so timed_run's process-tree RAM monitor sees
# the SnpEff JVM and SnpSift JVM grandchildren (traverses bash → java ×N).
# JAVA_BIN must be defined before SNPSIFT_PIPELINE so it can be embedded in
# the pipeline string — bare 'java' would not be in PATH inside bash -c.
JAVA_BIN="${HOME}/anaconda3/envs/snpeff/bin/java"
require_file "${JAVA_BIN}"

# Detect SnpEff DB availability
SNPEFF_DB_ACTIVE="${SNPEFF_DB}"
SNPEFF_DATA_DIR="$(dirname "${SNPEFF_JAR}")/data"
if [[ ! -d "${SNPEFF_DATA_DIR}/${SNPEFF_DB}" ]]; then
    SNPEFF_DB_ACTIVE="GRCh38.p14"
    log "  WARNING: ${SNPEFF_DB} not found — falling back to ${SNPEFF_DB_ACTIVE}."
    log "  Run: bash benchmark/resolve_db_gaps.sh --skip-convert  to fix."
fi
log "  SnpEff DB: ${SNPEFF_DB_ACTIVE}"

# Build SnpSift annotation pipeline string based on available VCFs
SNPSIFT_PIPELINE=""
if [[ -f "${VCFDB_GNOMAD411_EXOME}" ]]; then
    SNPSIFT_PIPELINE+=" | ${JAVA_BIN} -Xmx16g -jar ${SNPSIFT_JAR} annotate -tabix ${VCFDB_GNOMAD411_EXOME} -"
    log "  gnomAD: v4.1.1 exome VCF (${VCFDB_GNOMAD411_EXOME})"
else
    SNPSIFT_PIPELINE+=" | ${JAVA_BIN} -Xmx16g -jar ${SNPSIFT_JAR} annotate -tabix ${FILTER_GNOMAD_V2_VCF} -"
    log "  WARNING: gnomAD v4.1.1 VCF not found — using v2.1 fallback."
    log "  Run: bash benchmark/resolve_db_gaps.sh  to build v4.1.1 VCF."
fi
if [[ -f "${VCFDB_CLINVAR}" ]]; then
    SNPSIFT_PIPELINE+=" | ${JAVA_BIN} -Xmx16g -jar ${SNPSIFT_JAR} annotate -tabix ${VCFDB_CLINVAR} -"
    log "  ClinVar: June 2026 VCF (${VCFDB_CLINVAR})"
else
    log "  WARNING: ClinVar VCF not found — ClinVar lookup skipped for SnpSift."
    log "  Run: bash benchmark/resolve_db_gaps.sh  to build."
fi
if [[ -f "${VCFDB_DBNSFP}" ]]; then
    SNPSIFT_PIPELINE+=" | ${JAVA_BIN} -Xmx16g -jar ${SNPSIFT_JAR} annotate -tabix ${VCFDB_DBNSFP} -"
    log "  dbNSFP: v4.7a VCF (${VCFDB_DBNSFP})"
else
    log "  WARNING: dbNSFP VCF not found — dbNSFP lookup skipped for SnpSift."
fi

for rep in $(seq 1 "${N_REPS}"); do
    out_vcf="${OUT_DIR}/snpeff_rep${rep}.vcf"
    rm -f "${out_vcf}"
    run_rep "SnpEff" "${rep}" "${out_vcf}" \
        bash -c \
        "${JAVA_BIN} -Xmx32g -jar ${SNPEFF_JAR} ann ${SNPEFF_DB_ACTIVE} -noStats -noLog ${GIAB_MERGED} \
        ${SNPSIFT_PIPELINE} > ${out_vcf}"
done

fi  # end VARNOVA_ONLY gate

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
