#!/usr/bin/env bash
# =============================================================================
# Benchmark 4 — GIAB Robustness Validation
#
# Evaluates VarNova annotation robustness across seven independent GIAB
# benchmark genomes spanning three population ancestries.
#
# Samples:
#   HG001 NA12878 (CEU female)          — GIAB v4.2.1
#   HG002 NA24385 (Ashkenazi son)       — GIAB v4.2.1
#   HG003 NA24149 (Ashkenazi father)    — GIAB v4.2.1
#   HG004 NA24143 (Ashkenazi mother)    — GIAB v4.2.1
#   HG005 NA24631 (Han Chinese son)     — GIAB v4.2.1
#   HG006 NA24694 (Han Chinese father)  — GIAB v4.2.1
#   HG007 NA24695 (Han Chinese mother)  — GIAB v4.2.1
#
# Metrics per sample (VarNova vs ANNOVAR as pairwise reference):
#   • Func.refGene concordance (%)
#   • Gene.refGene concordance (%)
#   • ExonicFunc.refGene concordance (%)
#   • HGVS.c (AAChange cDNA-level) concordance (%)
#   • Wall time (VarNova)
#
# Summary: mean ± SD across all 7 samples for each metric.
#
# Terminology: "reference concordance" (ANNOVAR used as pairwise reference,
# not ground truth — see accuracy/majority_vote.py for a 3-tool analysis).
#
# Usage:
#   bash benchmark/giab/run_giab.sh [--out-dir DIR] [--skip-annovar]
# =============================================================================

set -uo pipefail
source "$(dirname "$0")/../config.sh"

RUN_TAG="$(date +%Y%m%d_%H%M%S)"
OUT_DIR="${REPO_ROOT}/benchmark/results/giab_${RUN_TAG}"
SKIP_ANNOVAR=0

while [[ $# -gt 0 ]]; do
    case $1 in
        --out-dir) OUT_DIR="$2"; shift ;;
        --out-dir=*) OUT_DIR="${1#*=}" ;;
        --skip-annovar) SKIP_ANNOVAR=1 ;;
        *) die "Unknown option: $1" ;;
    esac
    shift
done
mkdir -p "${OUT_DIR}"

log "==================================================================="
log " Benchmark 4 — GIAB Robustness Validation"
log " Output      : ${OUT_DIR}"
log " Threads     : ${THREADS}"
log " Skip ANNOVAR: ${SKIP_ANNOVAR}"
log "==================================================================="

require_file "${VARNOVA}"
require_file "${COMPUTE_ACCURACY_PY}"

# ── Per-sample results collector ──────────────────────────────────────────────
RAW_TSV="${OUT_DIR}/giab_raw.tsv"
echo -e "Sample\tVariants\tVarNova_wall_sec\tANNOVAR_wall_sec\t\
Func_concordance_pct\tGene_concordance_pct\tExonicFunc_concordance_pct\t\
AAChange_concordance_pct" > "${RAW_TSV}"

for sample in "${GIAB_SAMPLES[@]}"; do
    vcf="${GIAB_VCF[$sample]}"
    if [[ ! -f "${vcf}" ]]; then
        log "SKIP: ${sample} VCF not found at ${vcf}"
        continue
    fi

    sample_dir="${OUT_DIR}/${sample}"
    mkdir -p "${sample_dir}"
    n=$(count_vcf "${vcf}")
    log ""
    log "=== ${sample} (${n} variants) ==="

    # ── VarNova ──────────────────────────────────────────────────────────────
    log "  Running VarNova ..."
    VN_OUT="${sample_dir}/varnova_gene.tsv"
    read vn_wall _ _ < <(timed_run "${sample_dir}/varnova.log" \
        "${VARNOVA}" table \
            --input "${vcf}" \
            --gene-db "${ANNOVAR_DB}/hg38_refGene.txt" \
            --threads "${THREADS}" \
            -o "${VN_OUT}" \
            2>/dev/null)
    log "    VarNova: wall=${vn_wall}s"

    # ── ANNOVAR ──────────────────────────────────────────────────────────────
    AN_TSV=""
    annovar_wall="."
    if [[ "${SKIP_ANNOVAR}" -eq 0 ]]; then
        log "  Running ANNOVAR ..."
        AN_INPUT="${sample_dir}/annovar.avinput"
        perl "${ANNOVAR_CONVERT_PL}" \
            -format vcf4 "${vcf}" \
            -outfile "${sample_dir}/annovar" \
            -includeinfo 2>"${sample_dir}/annovar_convert.log" || true

        if [[ -f "${AN_INPUT}" ]]; then
            read annovar_wall _ _ < <(timed_run "${sample_dir}/annovar.log" \
                perl "${ANNOVAR_TABLE_PL}" \
                    "${AN_INPUT}" "${ANNOVAR_DB}" \
                    -buildver hg38 \
                    -out "${sample_dir}/annovar_out" \
                    -remove -protocol refGene -operation g -nastring . \
                    2>/dev/null)
            AN_TSV=$(ls "${sample_dir}/annovar_out".hg38_multianno.txt 2>/dev/null | head -1 || echo "")
            log "    ANNOVAR: wall=${annovar_wall}s"
        fi
    fi

    # ── Concordance ───────────────────────────────────────────────────────────
    log "  Computing concordance ..."
    CONC_REPORT="${sample_dir}/concordance_report.txt"
    ARGS=(--varnova "${VN_OUT}" --out-dir "${sample_dir}")
    [[ -n "${AN_TSV}" && -f "${AN_TSV}" ]] && ARGS+=(--annovar "${AN_TSV}")
    python3 "${COMPUTE_ACCURACY_PY}" "${ARGS[@]}" 2>&1 > "${CONC_REPORT}" || true

    # Parse concordance numbers
    func_pct=$(grep -oP "Func\.refGene: \K[\d.]+" "${CONC_REPORT}" | head -1 || echo ".")
    gene_pct=$(grep -oP "Gene\.refGene: \K[\d.]+" "${CONC_REPORT}" | head -1 || echo ".")
    exonic_pct=$(grep -oP "ExonicFunc\.refGene: \K[\d.]+" "${CONC_REPORT}" | head -1 || echo ".")
    aachange_pct=$(grep -oP "at least one shared.*?: \K[\d.]+" "${CONC_REPORT}" | head -1 || echo ".")

    echo -e "${sample}\t${n}\t${vn_wall}\t${annovar_wall}\t\
${func_pct}\t${gene_pct}\t${exonic_pct}\t${aachange_pct}" >> "${RAW_TSV}"

    log "  Func=${func_pct}%  Gene=${gene_pct}%  ExonicFunc=${exonic_pct}%  HGVS.c=${aachange_pct}%"
done

# ── Summary: mean ± SD across all 7 samples ──────────────────────────────────
log ""
log "--- Computing summary statistics across all samples ---"
SUMMARY_TSV="${OUT_DIR}/giab_results.tsv"

python3 - "${RAW_TSV}" "${SUMMARY_TSV}" <<'PYEOF'
import sys, csv, math
from collections import defaultdict

raw_tsv, out_tsv = sys.argv[1], sys.argv[2]

cols = ["Func_concordance_pct", "Gene_concordance_pct",
        "ExonicFunc_concordance_pct", "AAChange_concordance_pct",
        "VarNova_wall_sec"]
data = {c: [] for c in cols}
rows = []

with open(raw_tsv) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        rows.append(row)
        for c in cols:
            v = row.get(c, ".")
            if v != ".":
                try: data[c].append(float(v))
                except: pass

def mean(v): return sum(v)/len(v) if v else None
def sd(v):
    if len(v) < 2: return None
    m = mean(v)
    return math.sqrt(sum((x-m)**2 for x in v)/(len(v)-1))
def fmt(v, d=3): return f"{v:.{d}f}" if v is not None else "."

# Write per-sample + summary rows
with open(out_tsv, "w", newline="") as f:
    fieldnames = ["Sample", "Variants", "VarNova_wall_sec",
                  "Func_concordance_pct", "Gene_concordance_pct",
                  "ExonicFunc_concordance_pct", "AAChange_concordance_pct"]
    w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t",
                       extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

    # Mean row
    w.writerow({
        "Sample": "Mean",
        "Variants": fmt(mean([float(r["Variants"]) for r in rows if r["Variants"] != "."]), 0),
        "VarNova_wall_sec": fmt(mean(data["VarNova_wall_sec"])),
        "Func_concordance_pct": fmt(mean(data["Func_concordance_pct"])),
        "Gene_concordance_pct": fmt(mean(data["Gene_concordance_pct"])),
        "ExonicFunc_concordance_pct": fmt(mean(data["ExonicFunc_concordance_pct"])),
        "AAChange_concordance_pct": fmt(mean(data["AAChange_concordance_pct"])),
    })
    # SD row
    w.writerow({
        "Sample": "SD",
        "Variants": ".",
        "VarNova_wall_sec": fmt(sd(data["VarNova_wall_sec"])),
        "Func_concordance_pct": fmt(sd(data["Func_concordance_pct"])),
        "Gene_concordance_pct": fmt(sd(data["Gene_concordance_pct"])),
        "ExonicFunc_concordance_pct": fmt(sd(data["ExonicFunc_concordance_pct"])),
        "AAChange_concordance_pct": fmt(sd(data["AAChange_concordance_pct"])),
    })

print("\nGIAB robustness summary:")
import subprocess
subprocess.run(["column", "-t", "-s\t", out_tsv])
PYEOF

log ""
log "==================================================================="
log " GIAB robustness validation complete"
log " Results TSV : ${SUMMARY_TSV}"
log " Raw data    : ${RAW_TSV}"
log "==================================================================="
