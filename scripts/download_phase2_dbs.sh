#!/usr/bin/env bash
# Download Phase 2 essential annotation databases for VarNova
# Databases: gnomAD Constraint, SpliceAI v1.3.1, dbSNP b156, CADD v1.7
#
# Usage:
#   bash scripts/download_phase2_dbs.sh [--out-dir humandb/] [--all]
#
# Individual downloads can be triggered with flags:
#   --constraint   gnomAD v4.1 gene constraint TSV
#   --spliceai     SpliceAI v1.3.1 precomputed SNV scores (~2 GB)
#   --dbsnp        dbSNP b156 rsIDs (~80 GB, optional)
#   --cadd         CADD v1.7 whole-genome scores (~88 GB, optional)
#   --all          download all of the above

set -euo pipefail

OUT_DIR="humandb"
DO_CONSTRAINT=false
DO_SPLICEAI=false
DO_DBSNP=false
DO_CADD=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --out-dir)    OUT_DIR="$2"; shift 2 ;;
        --constraint) DO_CONSTRAINT=true; shift ;;
        --spliceai)   DO_SPLICEAI=true;   shift ;;
        --dbsnp)      DO_DBSNP=true;      shift ;;
        --cadd)       DO_CADD=true;       shift ;;
        --all)        DO_CONSTRAINT=true; DO_SPLICEAI=true; DO_DBSNP=true; DO_CADD=true; shift ;;
        -h|--help)
            echo "Usage: bash $0 [--out-dir humandb/] [--constraint] [--spliceai] [--dbsnp] [--cadd] [--all]"
            exit 0 ;;
        *) echo "Unknown flag: $1"; exit 1 ;;
    esac
done

if ! $DO_CONSTRAINT && ! $DO_SPLICEAI && ! $DO_DBSNP && ! $DO_CADD; then
    echo "Usage: bash $0 [--constraint] [--spliceai] [--dbsnp] [--cadd] [--all]"
    echo ""
    echo "  --constraint  gnomAD v4.1 gene constraint (small, ~5 MB)"
    echo "  --spliceai    SpliceAI v1.3.1 SNV scores (~2 GB compressed)"
    echo "  --dbsnp       dbSNP b156 rsIDs (~80 GB compressed, large)"
    echo "  --cadd        CADD v1.7 whole-genome PHRED (~88 GB compressed, very large)"
    echo "  --all         download all of the above"
    exit 0
fi

mkdir -p "$OUT_DIR"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ── Utility ────────────────────────────────────────────────────────────────────

download() {
    local url="$1" dest="$2"
    if [[ -f "$dest" ]]; then
        echo "  [skip] $(basename "$dest") already exists"
        return 0
    fi
    echo "  [down] $(basename "$dest")"
    wget -q --show-progress -O "$dest" "$url" || { echo "  [FAIL] $url"; return 1; }
}

# ── 1. gnomAD Constraint ───────────────────────────────────────────────────────

if $DO_CONSTRAINT; then
    echo ""
    echo "=== gnomAD v4.1 Gene Constraint ==="
    # ~2 MB TSV, direct download (plain text, no decompression needed)
    CONSTRAINT_URL="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"
    CONSTRAINT_OUT="$OUT_DIR/gnomad.v4.1.constraint_metrics.tsv"
    download "$CONSTRAINT_URL" "$CONSTRAINT_OUT"
    if [[ -f "$CONSTRAINT_OUT" ]]; then
        LINES=$(wc -l < "$CONSTRAINT_OUT")
        echo "  [ok]  $LINES lines"
        echo ""
        echo "  Use with VarNova:"
        echo "    varnova table ... --constraint-db $CONSTRAINT_OUT"
    fi
fi

# ── 2. SpliceAI v1.3.1 ────────────────────────────────────────────────────────

if $DO_SPLICEAI; then
    echo ""
    echo "=== SpliceAI v1.3.1 Precomputed SNV Scores ==="
    # Hosted on gnomAD GCS (free, no login required)
    SPLICEAI_SNV_URL="https://storage.googleapis.com/gcp-public-data--gnomad/papers/2019-spliceai/spliceai_scores.masked.snv.hg38.vcf.gz"
    SPLICEAI_INDEL_URL="https://storage.googleapis.com/gcp-public-data--gnomad/papers/2019-spliceai/spliceai_scores.masked.indel.hg38.vcf.gz"
    SPLICEAI_SNV="$OUT_DIR/spliceai_scores.masked.snv.hg38.vcf.gz"
    SPLICEAI_INDEL="$OUT_DIR/spliceai_scores.masked.indel.hg38.vcf.gz"

    download "$SPLICEAI_SNV_URL"   "$SPLICEAI_SNV"
    download "$SPLICEAI_INDEL_URL" "$SPLICEAI_INDEL"

    if [[ -f "$SPLICEAI_SNV" ]]; then
        echo "  Converting to VarNova format..."
        python3 "$SCRIPT_DIR/prepare_spliceai.py" "$SPLICEAI_SNV" "$SPLICEAI_INDEL" \
            --out-dir "$OUT_DIR" --genome hg38 --stem spliceai13
        echo ""
        echo "  Use with VarNova:"
        echo "    varnova table ... --filter-db $OUT_DIR/hg38_spliceai13.txt \\"
        echo "      --db-columns SpliceAI_MaxDelta"
    fi
fi

# ── 3. dbSNP b156 ─────────────────────────────────────────────────────────────

if $DO_DBSNP; then
    echo ""
    echo "=== dbSNP b156 rsIDs (~80 GB — may take several hours) ==="
    DBSNP_URL="https://ftp.ncbi.nlm.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz"
    DBSNP_FILE="$OUT_DIR/GCF_000001405.40.gz"

    download "$DBSNP_URL" "$DBSNP_FILE"

    if [[ -f "$DBSNP_FILE" ]]; then
        echo "  Converting to VarNova format (this may take 30-60 min)..."
        python3 "$SCRIPT_DIR/prepare_dbsnp.py" "$DBSNP_FILE" \
            --out-dir "$OUT_DIR" --genome hg38 --build 156
        echo ""
        echo "  Use with VarNova:"
        echo "    varnova table ... --filter-db $OUT_DIR/hg38_dbsnp156.txt --label rsID"
        echo "  Or use the existing ANNOVAR avsnp151 instead (same purpose, compatible format):"
        echo "    varnova download --db-dir $OUT_DIR refGene avsnp151"
    fi
fi

# ── 4. CADD v1.7 ──────────────────────────────────────────────────────────────

if $DO_CADD; then
    echo ""
    echo "=== CADD v1.7 Whole-Genome Scores (~88 GB — very large download) ==="
    echo "  NOTE: Consider using dbNSFP instead — it includes CADD_phred scores"
    echo "  alongside 60+ other functional scores in a single file."
    echo "  varnova download --db-dir $OUT_DIR dbnsfp47a"
    echo ""
    CADD_SNV_URL="https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz"
    CADD_INDEL_URL="https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/gnomad.genomes.r4.0.indel.tsv.gz"
    CADD_SNV="$OUT_DIR/whole_genome_SNVs.v1.7.tsv.gz"
    CADD_INDEL="$OUT_DIR/gnomad.genomes.r4.0.indel.v1.7.tsv.gz"

    read -rp "  Download CADD (~88 GB + ~5 GB)? [y/N] " confirm
    if [[ "${confirm,,}" == "y" ]]; then
        download "$CADD_SNV_URL"   "$CADD_SNV"
        download "$CADD_INDEL_URL" "$CADD_INDEL"
        if [[ -f "$CADD_SNV" ]]; then
            echo "  Converting to VarNova format (this may take several hours)..."
            python3 "$SCRIPT_DIR/prepare_cadd.py" "$CADD_SNV" "$CADD_INDEL" \
                --out-dir "$OUT_DIR" --genome hg38 --version 17
            echo ""
            echo "  Use with VarNova:"
            echo "    varnova table ... --filter-db $OUT_DIR/hg38_cadd17.txt --db-columns CADD_phred"
        fi
    else
        echo "  Skipped. Run with --cadd to download, or use dbNSFP for CADD scores."
    fi
fi

echo ""
echo "=== Phase 2 database setup complete ==="
echo ""
echo "Quick-start example with all Phase 2 databases:"
echo "  varnova table -i sample.vcf \\"
echo "    --gene-db $OUT_DIR/hg38_refGene.txt \\"
echo "    --filter-db $OUT_DIR/hg38_gnomad41_exome.txt \\"
echo "    --filter-db $OUT_DIR/hg38_clinvar_20260606.txt \\"
echo "    --filter-db $OUT_DIR/hg38_dbnsfp47a.txt \\"
echo "    --filter-db $OUT_DIR/hg38_spliceai13.txt \\"
echo "    --db-columns SpliceAI_MaxDelta \\"
echo "    --constraint-db $OUT_DIR/gnomad.v4.1.constraint_metrics.tsv \\"
echo "    --out-dir results/ -v"
