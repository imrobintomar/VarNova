#!/usr/bin/env bash
# =============================================================================
# Prepare VEP plugin data: dbNSFP (bgzip+tabix), ClinVar (bgzip+tabix)
# gnomAD bgz+tbi already ready at /media/drprabudh/m1/annovar/gnomad_vcf/
# =============================================================================

set -uo pipefail   # NOTE: no -e — pipes with head cause SIGPIPE under -e

DBNSFP_DIR="/media/drprabudh/m1/annovar/dbNSFP4.7a"
GNOMAD_DIR="/media/drprabudh/m1/annovar/gnomad_vcf"
CLINVAR_ANNOVAR="/media/drprabudh/m1/annovar2025/annovar/humandb/hg38_clinvar_20260606.txt"
VEP_CACHE="/media/drprabudh/m1/vep_cache"
THREADS=48

DBNSFP_OUT="$DBNSFP_DIR/dbNSFP4.7a_combined.gz"
CLINVAR_OUT="$VEP_CACHE/clinvar.vcf.bgz"

log() { echo "[$(date '+%H:%M:%S')] $*"; }

# ═══════════════════════════════════════════════════════════════════════════════
# 1. dbNSFP — combine per-chromosome gz files, bgzip, tabix-index
# ═══════════════════════════════════════════════════════════════════════════════

if [[ -f "$DBNSFP_OUT" && -f "${DBNSFP_OUT}.tbi" ]]; then
    log "dbNSFP already prepared — skipping"
else
    log "=== Preparing dbNSFP4.7a ==="
    log "  Combining 69 GB across all chromosomes (~20-30 min)..."

    DBNSFP_TMP="$DBNSFP_DIR/dbNSFP4.7a_combined_unsorted.tsv"

    # Step 1: write header (use || true to absorb SIGPIPE from head)
    log "  Step 1/3: extracting header..."
    { zcat "$DBNSFP_DIR/dbNSFP4.7a_variant.chr1.gz" | head -1; } > "$DBNSFP_TMP" || true

    # Step 2: append all chromosomes without header line
    log "  Step 2/3: concatenating chromosomes..."
    for chr in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y M; do
        f="$DBNSFP_DIR/dbNSFP4.7a_variant.chr${chr}.gz"
        if [[ -f "$f" ]]; then
            log "    chr${chr}..."
            zcat "$f" | tail -n +2 >> "$DBNSFP_TMP"
        fi
    done

    # Step 3: bgzip + tabix
    log "  Step 3/3: bgzipping and indexing..."
    bgzip --threads "$THREADS" -c "$DBNSFP_TMP" > "$DBNSFP_OUT"
    tabix -s 1 -b 2 -e 2 "$DBNSFP_OUT"
    rm -f "$DBNSFP_TMP"

    log "  dbNSFP ready: $DBNSFP_OUT"
fi

# ═══════════════════════════════════════════════════════════════════════════════
# 2. gnomAD — already bgz+tbi, just report status
# ═══════════════════════════════════════════════════════════════════════════════

log "=== gnomAD status ==="
COUNT=0
for f in "$GNOMAD_DIR"/*.vcf.bgz; do
    [[ -f "${f}.tbi" ]] && COUNT=$((COUNT+1))
done
log "  $COUNT chromosomes with bgz+tbi — ready for --custom"

# ═══════════════════════════════════════════════════════════════════════════════
# 3. ClinVar — convert ANNOVAR flat → bgzip VCF + tabix
# ═══════════════════════════════════════════════════════════════════════════════

if [[ -f "$CLINVAR_OUT" && -f "${CLINVAR_OUT}.tbi" ]]; then
    log "ClinVar already prepared — skipping"
else
    log "=== Preparing ClinVar VCF ==="

    CLINVAR_TMP="$VEP_CACHE/clinvar_tmp.vcf"

    log "  Writing VCF header..."
    cat > "$CLINVAR_TMP" << 'EOF'
##fileformat=VCFv4.1
##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar clinical significance">
##INFO=<ID=CLNDN,Number=.,Type=String,Description="ClinVar disease name">
##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="ClinVar review status">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
EOF

    log "  Converting ANNOVAR format → VCF and sorting (~2 min)..."
    # ANNOVAR cols: 1=Chr 2=Start 4=Ref 5=Alt 6=ID 9=CLNDN 11=CLNREVSTAT 12=CLNSIG
    tail -n +2 "$CLINVAR_ANNOVAR" | \
    awk -F'\t' 'BEGIN{OFS="\t"} {
        chrom=$1; pos=$2; ref=$4; alt=$5; id=$6
        clnsig=$12; clndn=$9; revstat=$11
        # skip missing or symbolic alleles
        if (ref=="." || alt=="." || length(ref)==0 || length(alt)==0) next
        # replace spaces with underscores in info fields
        gsub(/ /, "_", clnsig); gsub(/ /, "_", clndn); gsub(/ /, "_", revstat)
        # add chr prefix if missing
        if (chrom !~ /^chr/) chrom = "chr"chrom
        print chrom, pos, id, ref, alt, ".", ".", \
              "CLNSIG="clnsig";CLNDN="clndn";CLNREVSTAT="revstat
    }' | sort -k1,1V -k2,2n >> "$CLINVAR_TMP"

    log "  bgzipping..."
    bgzip --threads "$THREADS" -c "$CLINVAR_TMP" > "$CLINVAR_OUT"
    log "  tabix indexing..."
    tabix -p vcf "$CLINVAR_OUT"
    rm -f "$CLINVAR_TMP"

    log "  ClinVar ready: $CLINVAR_OUT"
fi

# ═══════════════════════════════════════════════════════════════════════════════
# Summary
# ═══════════════════════════════════════════════════════════════════════════════

echo ""
echo "============================================="
echo "VEP plugin data:"
printf "  dbNSFP : %s\n" "$([ -f "$DBNSFP_OUT" ] && [ -f "${DBNSFP_OUT}.tbi" ] && echo 'READY' || echo 'MISSING')"
printf "  gnomAD : %s chromosomes available\n" "$COUNT"
printf "  ClinVar: %s\n" "$([ -f "$CLINVAR_OUT" ] && [ -f "${CLINVAR_OUT}.tbi" ] && echo 'READY' || echo 'MISSING')"
echo ""
echo "Run benchmark:"
echo "  bash /media/drprabudh/m3/varnova/benchmark/benchmark.sh"
echo "============================================="
