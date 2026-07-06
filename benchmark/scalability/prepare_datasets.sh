#!/usr/bin/env bash
# =============================================================================
# Prepare real GIAB-derived datasets for the scalability and performance benchmarks.
#
# All datasets use REAL variant calls from GIAB benchmark VCFs.
# No synthetic variants are generated.
#
# Outputs:
#   testVCF/giab/GIAB_all7_merged.vcf    ~28M variants (performance benchmark)
#   testVCF/giab_scale/giab_1M.vcf        1M variants (scalability)
#   testVCF/giab_scale/giab_10M.vcf      10M variants (scalability)
#
# The merged file is also used as the 28M dataset in the scalability benchmark.
# For 50M/100M scale points, download 1000 Genomes Project per-sample VCFs:
#   https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/
#       1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/
# =============================================================================

set -euo pipefail
source "$(dirname "$0")/../config.sh"

mkdir -p "${SCALE_DIR}"

# ── 1. Merge all 7 GIAB samples into a single VCF (performance benchmark) ─────
log "=== Merging all 7 GIAB samples ==="
if [[ -f "${GIAB_MERGED}" ]]; then
    n=$(count_vcf "${GIAB_MERGED}")
    log "Already exists: ${GIAB_MERGED} (${n} variants)"
else
    # Write a unified header, then concatenate data lines from all samples.
    # Variants are NOT deduplicated — each sample is an independent individual;
    # the same genomic site can legitimately appear in multiple samples (representing
    # independent observed events, not duplication). Deduplication would remove
    # real data and artificially reduce the dataset size.
    log "Building merged VCF header..."
    grep "^#" "${GIAB_HG001}" > "${GIAB_MERGED}.tmp"

    for sample in "${GIAB_SAMPLES[@]}"; do
        vcf="${GIAB_VCF[$sample]}"
        require_file "${vcf}"
        log "  Adding ${sample}: ${vcf}"
        grep -v "^#" "${vcf}" >> "${GIAB_MERGED}.tmp"
    done

    mv "${GIAB_MERGED}.tmp" "${GIAB_MERGED}"
    n=$(count_vcf "${GIAB_MERGED}")
    log "Merged VCF: ${GIAB_MERGED} (${n} variants)"
fi

# ── 2. 1M subset — first 1M variants from HG002 ──────────────────────────────
log "=== Creating 1M subset ==="
if [[ -f "${SCALE_1M}" ]]; then
    log "Already exists: ${SCALE_1M}"
else
    grep "^#" "${GIAB_HG002}" > "${SCALE_1M}"
    grep -v "^#" "${GIAB_HG002}" | head -1000000 >> "${SCALE_1M}"
    n=$(count_vcf "${SCALE_1M}")
    log "1M subset: ${SCALE_1M} (${n} variants)"
fi

# ── 3. 10M subset — first 10M from HG001+HG002+HG003 ────────────────────────
log "=== Creating 10M subset ==="
if [[ -f "${SCALE_10M}" ]]; then
    log "Already exists: ${SCALE_10M}"
else
    grep "^#" "${GIAB_HG001}" > "${SCALE_10M}"
    {
        grep -v "^#" "${GIAB_HG001}"
        grep -v "^#" "${GIAB_HG002}"
        grep -v "^#" "${GIAB_HG003}"
    } | head -10000000 >> "${SCALE_10M}"
    n=$(count_vcf "${SCALE_10M}")
    log "10M subset: ${SCALE_10M} (${n} variants)"
fi

log ""
log "=== Dataset summary ==="
for f in "${SCALE_1M}" "${SCALE_10M}" "${GIAB_MERGED}"; do
    if [[ -f "$f" ]]; then
        n=$(count_vcf "$f")
        printf "  %-55s %'d variants\n" "$(basename $f)" "$n"
    fi
done
log ""
log "For 50M/100M scale points, download 1000 Genomes high-coverage VCFs:"
log "  https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
log "      1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
log "  Approximately 25 samples × 4.5M variants/sample = 112M real variants"
