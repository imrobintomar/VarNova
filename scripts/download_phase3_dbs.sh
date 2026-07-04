#!/usr/bin/env bash
# Download and prepare Phase 3 SV annotation databases for VarNova
# Databases: gnomAD-SV v4.1, DGV, ClinGen Dosage Sensitivity
#
# Usage:
#   bash scripts/download_phase3_dbs.sh [--out-dir humandb/] [--all]
#
# Individual flags:
#   --gnomad-sv   gnomAD-SV v4.1 per-chromosome VCFs (~4 GB total)
#   --dgv         DGV GRCh38 variant list (~30 MB)
#   --clingen     ClinGen Dosage Sensitivity gene list (<1 MB)
#   --all         download all three

set -euo pipefail

OUT_DIR="humandb"
DO_GNOMAD_SV=false
DO_DGV=false
DO_CLINGEN=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --out-dir)   OUT_DIR="$2"; shift 2 ;;
        --gnomad-sv) DO_GNOMAD_SV=true; shift ;;
        --dgv)       DO_DGV=true;       shift ;;
        --clingen)   DO_CLINGEN=true;   shift ;;
        --all)       DO_GNOMAD_SV=true; DO_DGV=true; DO_CLINGEN=true; shift ;;
        -h|--help)
            echo "Usage: bash $0 [--out-dir humandb/] [--gnomad-sv] [--dgv] [--clingen] [--all]"
            exit 0 ;;
        *) echo "Unknown flag: $1"; exit 1 ;;
    esac
done

if ! $DO_GNOMAD_SV && ! $DO_DGV && ! $DO_CLINGEN; then
    echo "Usage: bash $0 [--gnomad-sv] [--dgv] [--clingen] [--all]"
    echo ""
    echo "  --gnomad-sv  gnomAD-SV v4.1 population frequencies (~4 GB)"
    echo "  --dgv        DGV GRCh38 benign SV catalogue (~30 MB)"
    echo "  --clingen    ClinGen Dosage Sensitivity gene scores (<1 MB)"
    echo "  --all        download all three"
    exit 0
fi

mkdir -p "$OUT_DIR"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ── gnomAD-SV v4.1 ────────────────────────────────────────────────────────────

if $DO_GNOMAD_SV; then
    echo ""
    echo "=== gnomAD-SV v4.1 (~4 GB for all autosomes + sex chromosomes) ==="
    GNOMAD_SV_BASE="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv"
    VCF_FILES=()

    for CHR in {1..22} X Y; do
        VCF_FILE="$OUT_DIR/gnomad.v4.1.sv.chr${CHR}.sites.vcf.bgz"
        if [[ ! -f "$VCF_FILE" ]]; then
            echo "  downloading chr${CHR}..."
            wget -q --show-progress -O "$VCF_FILE" \
                "${GNOMAD_SV_BASE}/gnomad.v4.1.sv.chr${CHR}.sites.vcf.bgz" || {
                echo "  [skip] chr${CHR} not available"
                rm -f "$VCF_FILE"
                continue
            }
        else
            echo "  [skip] chr${CHR} already downloaded"
        fi
        VCF_FILES+=("$VCF_FILE")
    done

    if [[ ${#VCF_FILES[@]} -gt 0 ]]; then
        echo "  Converting ${#VCF_FILES[@]} VCF files to VarNova SvDb format..."
        python3 "$SCRIPT_DIR/prepare_gnomad_sv.py" "${VCF_FILES[@]}" \
            --out-dir "$OUT_DIR" --genome hg38 --version 41
        echo ""
        echo "  Use with VarNova (requires --split-output):"
        echo "    varnova table ... --split-output --gnomad-sv-db $OUT_DIR/hg38_gnomad_sv41.txt"
    fi
fi

# ── DGV ───────────────────────────────────────────────────────────────────────

if $DO_DGV; then
    echo ""
    echo "=== DGV GRCh38 (~30 MB) ==="
    DGV_URL="http://dgv.tcag.ca/dgv/docs/GRCh38_hg38_variants_2020-02-25.txt"
    DGV_FILE="$OUT_DIR/GRCh38_hg38_variants_2020-02-25.txt"

    if [[ ! -f "$DGV_FILE" ]]; then
        echo "  downloading DGV..."
        wget -q --show-progress -O "$DGV_FILE" "$DGV_URL" || {
            echo "  [FAIL] Could not download DGV. Check: http://dgv.tcag.ca/dgv/app/downloads"
            DGV_FILE=""
        }
    else
        echo "  [skip] DGV already downloaded"
    fi

    if [[ -n "${DGV_FILE:-}" && -f "$DGV_FILE" ]]; then
        echo "  Converting to VarNova SvDb format..."
        python3 "$SCRIPT_DIR/prepare_dgv.py" "$DGV_FILE" \
            --out-dir "$OUT_DIR" --genome hg38
        echo ""
        echo "  Use with VarNova (requires --split-output):"
        echo "    varnova table ... --split-output --dgv-db $OUT_DIR/hg38_dgv.txt"
    fi
fi

# ── ClinGen Dosage Sensitivity ─────────────────────────────────────────────────

if $DO_CLINGEN; then
    echo ""
    echo "=== ClinGen Dosage Sensitivity Gene List (<1 MB) ==="
    CLINGEN_URL="https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv"
    CLINGEN_FILE="$OUT_DIR/ClinGen_gene_curation_list_GRCh38.tsv"

    if [[ ! -f "$CLINGEN_FILE" ]]; then
        echo "  downloading ClinGen dosage sensitivity..."
        wget -q --show-progress -O "$CLINGEN_FILE" "$CLINGEN_URL" || {
            echo "  [FAIL] Could not download. Check: https://search.clinicalgenome.org/kb/gene-dosage"
            CLINGEN_FILE=""
        }
    else
        LINES=$(wc -l < "$CLINGEN_FILE")
        echo "  [skip] ClinGen already downloaded ($LINES lines)"
    fi

    if [[ -n "${CLINGEN_FILE:-}" && -f "$CLINGEN_FILE" ]]; then
        GENES=$(grep -vc '^#' "$CLINGEN_FILE" 2>/dev/null || echo "?")
        echo "  Ready: $GENES curated genes"
        echo ""
        echo "  Use with VarNova (requires --split-output):"
        echo "    varnova table ... --split-output --clingen-db $CLINGEN_FILE"
    fi
fi

echo ""
echo "=== Phase 3 SV database setup complete ==="
echo ""
echo "Full SV annotation example:"
echo "  varnova table -i sample.vcf \\"
echo "    --gene-db $OUT_DIR/hg38_refGene.txt \\"
echo "    --filter-db $OUT_DIR/hg38_gnomad41_exome.txt \\"
echo "    --split-output \\"
echo "    --gnomad-sv-db  $OUT_DIR/hg38_gnomad_sv41.txt \\"
echo "    --dgv-db        $OUT_DIR/hg38_dgv.txt \\"
echo "    --clingen-db    $OUT_DIR/ClinGen_gene_curation_list_GRCh38.tsv \\"
echo "    --constraint-db $OUT_DIR/gnomad.v4.1.constraint_metrics.tsv \\"
echo "    --assembly hg38 --out-dir results/ -v"
