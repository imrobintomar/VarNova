#!/usr/bin/env bash
# =============================================================================
# Resolve database version and format gaps across benchmark tools
#
# Fixes identified by the deep audit:
#
#   Gap 1 — Gene model (RefSeq vs Ensembl)
#     VEP    : downloads homo_sapiens_refseq v115 GRCh38 cache → use --refseq
#     SnpEff : downloads GRCh38.mane.1.2.refseq (MANE select, RefSeq IDs)
#
#   Gap 2 — gnomAD version for SnpSift
#     Converts hg38_gnomad411_exome.txt → vcf/gnomad411_exome.vcf.gz + .tbi
#     (SNVs/MNVs only; indels skipped — require reference FASTA)
#
#   Gap 3 — ClinVar for VEP + SnpSift
#     Converts hg38_clinvar_20260606.txt → vcf/clinvar_20260606.vcf.gz + .tbi
#     (all variant types — ANNOVAR ClinVar txt carries the raw VCF INFO string)
#
#   Gap 4 — dbNSFP for VEP + SnpSift
#     Converts hg38_dbnsfp47a.txt → vcf/dbnsfp47a.vcf.gz + .tbi
#     (SIFT, PolyPhen2-HDIV, REVEL, CADD_phred; SNVs/MNVs only)
#
# After running this script, re-run the performance benchmark.
# All paths are sourced from benchmark/config.sh — no hardcoded paths here.
#
# Usage:
#   bash benchmark/resolve_db_gaps.sh [--skip-gene-model] [--skip-convert] [--dry-run]
#
#   --skip-gene-model  Skip VEP RefSeq cache + SnpEff MANE download (large)
#   --skip-convert     Skip ANNOVAR→VCF conversion (gnomAD, ClinVar, dbNSFP)
#   --dry-run          Print commands without executing
# =============================================================================

set -uo pipefail
source "$(dirname "$0")/config.sh"

SKIP_GENE_MODEL=false
SKIP_CONVERT=false
DRY_RUN=false
while [[ $# -gt 0 ]]; do
    case $1 in
        --skip-gene-model) SKIP_GENE_MODEL=true ;;
        --skip-convert)    SKIP_CONVERT=true ;;
        --dry-run)         DRY_RUN=true ;;
        *) die "Unknown option: $1" ;;
    esac
    shift
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VCF_DB_DIR="${VNIDX_CACHE}/vcf"
VEP_INSTALL="$(conda run -n vep which vep_install 2>/dev/null || true)"
SNPEFF_JAR="${SNPEFF_JAR}"

run() {
    if $DRY_RUN; then
        echo "  DRY-RUN: $*"
    else
        "$@"
    fi
}

log "==================================================================="
log " VarNova Benchmark — Resolve Database Gaps"
log " VCF output dir : ${VCF_DB_DIR}"
log " VEP cache dir  : ${VEP_CACHE}"
log "==================================================================="

mkdir -p "${VCF_DB_DIR}"

# ── Gap 1: Gene model ─────────────────────────────────────────────────────────
if ! $SKIP_GENE_MODEL; then

    log ""
    log "=== Gap 1a: VEP RefSeq cache (homo_sapiens_refseq v115 GRCh38) ==="
    if [[ -d "${VEP_CACHE}/homo_sapiens_refseq" ]]; then
        log "  Already present — skipping download."
    else
        log "  Downloading VEP RefSeq cache v115 GRCh38 (~25 GB) ..."
        log "  This enables --refseq flag for NCBI RefSeq gene models."
        VEP_REFSEQ_URL="https://ftp.ensembl.org/pub/release-115/variation/indexed_vep_cache/homo_sapiens_refseq_vep_115_GRCh38.tar.gz"
        VEP_REFSEQ_TAR="${VCF_DB_DIR}/homo_sapiens_refseq_vep_115_GRCh38.tar.gz"
        run wget --retry-connrefused --tries=10 --continue --no-verbose --show-progress \
            -O "${VEP_REFSEQ_TAR}" "${VEP_REFSEQ_URL}"
        log "  Extracting RefSeq cache to ${VEP_CACHE} ..."
        run tar -xzf "${VEP_REFSEQ_TAR}" -C "${VEP_CACHE}"
        rm -f "${VEP_REFSEQ_TAR}"
        log "  VEP RefSeq cache ready."
    fi

    log ""
    log "=== Gap 1b: SnpEff MANE RefSeq database (GRCh38.mane.1.2.refseq) ==="
    SNPEFF_DATA_DIR="$(dirname "${SNPEFF_JAR}")/data"
    if [[ -d "${SNPEFF_DATA_DIR}/GRCh38.mane.1.2.refseq" ]]; then
        log "  Already present — skipping download."
    else
        log "  Downloading GRCh38.mane.1.2.refseq (MANE select, RefSeq IDs) ..."
        run conda run -n snpeff java -Xmx4g \
            -jar "${SNPEFF_JAR}" download \
            GRCh38.mane.1.2.refseq -v
        log "  SnpEff MANE RefSeq database ready."
    fi

else
    log ""
    log "=== Gap 1: Gene model — skipped (--skip-gene-model) ==="
fi

# ── Gap 2-4: ANNOVAR → VCF conversion ────────────────────────────────────────
if ! $SKIP_CONVERT; then

    CONVERTER="${SCRIPT_DIR}/annovar_to_vcf.py"
    require_file "${CONVERTER}"

    log ""
    log "=== Gap 2: gnomAD v4.1.1 exome → VCF for SnpSift ==="
    GNOMAD_VCF="${VCF_DB_DIR}/gnomad411_exome.vcf.gz"
    if [[ -f "${GNOMAD_VCF}" && -f "${GNOMAD_VCF}.tbi" ]]; then
        log "  Already converted — skipping."
    else
        log "  Converting ${FILTER_GNOMAD411_EXOME} (18 GB, SNVs only) ..."
        require_file "${FILTER_GNOMAD411_EXOME}"
        run python3 "${CONVERTER}" gnomad "${FILTER_GNOMAD411_EXOME}" "${VCF_DB_DIR}"
        log "  gnomAD VCF ready: ${GNOMAD_VCF}"
    fi

    log ""
    log "=== Gap 3: ClinVar 2026-06 → VCF for VEP + SnpSift ==="
    CLINVAR_VCF="${VCF_DB_DIR}/clinvar_20260606.vcf.gz"
    if [[ -f "${CLINVAR_VCF}" && -f "${CLINVAR_VCF}.tbi" ]]; then
        log "  Already converted — skipping."
    else
        log "  Converting ${FILTER_CLINVAR} (2.4 GB, all variant types) ..."
        require_file "${FILTER_CLINVAR}"
        run python3 "${CONVERTER}" clinvar "${FILTER_CLINVAR}" "${VCF_DB_DIR}"
        log "  ClinVar VCF ready: ${CLINVAR_VCF}"
    fi

    log ""
    log "=== Gap 4: dbNSFP 4.7a → VCF for VEP + SnpSift ==="
    DBNSFP_VCF="${VCF_DB_DIR}/dbnsfp47a.vcf.gz"
    if [[ -f "${DBNSFP_VCF}" && -f "${DBNSFP_VCF}.tbi" ]]; then
        log "  Already converted — skipping."
    else
        log "  Converting ${FILTER_DBNSFP} (82 GB, SIFT/PP2/REVEL/CADD, SNVs only) ..."
        log "  Estimated time: 60-90 minutes."
        require_file "${FILTER_DBNSFP}"
        run python3 "${CONVERTER}" dbnsfp "${FILTER_DBNSFP}" "${VCF_DB_DIR}"
        log "  dbNSFP VCF ready: ${DBNSFP_VCF}"
    fi

else
    log ""
    log "=== Gap 2-4: ANNOVAR→VCF conversion — skipped (--skip-convert) ==="
fi

# ── Summary ───────────────────────────────────────────────────────────────────
log ""
log "==================================================================="
log " Gap resolution complete."
log ""
log " VCF databases in ${VCF_DB_DIR}:"
ls -lh "${VCF_DB_DIR}"/*.vcf.gz 2>/dev/null | awk '{print "  " $5 "\t" $9}' \
    || log "  (none yet)"
log ""
log " Update config.sh SNPEFF_DB to: GRCh38.mane.1.2.refseq"
log " Then re-run: bash benchmark/performance/run_performance.sh"
log "==================================================================="
