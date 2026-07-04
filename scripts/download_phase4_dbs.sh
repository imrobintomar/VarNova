#!/usr/bin/env bash
# Download and prepare Phase 4 MT databases for VarNova.
#
# Databases:
#   --gnomad-mt   gnomAD v3.1 chrM VCF (~90 MB)
#   --mitomap     MITOMAP disease mutations table (manual download required)
#   --mitotip     MitoTip tRNA pathogenicity scores
#   --pon-mtrna   PON-mt-tRNA predictions (manual download required)
#   --all         All databases (skips those requiring manual download)
#
# Usage:
#   ./download_phase4_dbs.sh --gnomad-mt --out-dir humandb/
#   ./download_phase4_dbs.sh --all --out-dir humandb/

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="humandb"
DO_GNOMAD_MT=0
DO_MITOMAP=0
DO_MITOTIP=0
DO_PON_MTRNA=0

usage() {
    grep '^#' "$0" | grep -v '^#!/' | sed 's/^# //' | sed 's/^#//'
    exit 0
}

while [[ $# -gt 0 ]]; do
    case $1 in
        --gnomad-mt)  DO_GNOMAD_MT=1 ;;
        --mitomap)    DO_MITOMAP=1 ;;
        --mitotip)    DO_MITOTIP=1 ;;
        --pon-mtrna)  DO_PON_MTRNA=1 ;;
        --all)        DO_GNOMAD_MT=1; DO_MITOTIP=1 ;;
        --out-dir)    OUT_DIR="$2"; shift ;;
        --out-dir=*)  OUT_DIR="${1#*=}" ;;
        -h|--help)    usage ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
    shift
done

if [[ $DO_GNOMAD_MT -eq 0 && $DO_MITOMAP -eq 0 && $DO_MITOTIP -eq 0 && $DO_PON_MTRNA -eq 0 ]]; then
    usage
fi

mkdir -p "$OUT_DIR"

# ─── gnomAD-MT ───────────────────────────────────────────────────────────────
if [[ $DO_GNOMAD_MT -eq 1 ]]; then
    echo "=== gnomAD v3.1 chrM ==="
    VCF="$OUT_DIR/gnomad.genomes.v3.1.sites.chrM.vcf.bgz"
    URL="https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/vcf/genomes/gnomad.genomes.v3.1.sites.chrM.vcf.bgz"

    if [[ ! -f "$VCF" ]]; then
        echo "Downloading gnomAD-MT VCF (~90 MB)..."
        if command -v aria2c &>/dev/null; then
            aria2c -x 8 -s 8 -o "$VCF" "$URL"
        else
            wget -c -O "$VCF" "$URL"
        fi
    else
        echo "Already downloaded: $VCF"
    fi

    echo "Converting to VarNova MtDb format..."
    python3 "$SCRIPT_DIR/prepare_gnomad_mt.py" "$VCF" --out-dir "$OUT_DIR" --version 31
    echo "Done: $OUT_DIR/gnomad_mt_v31.txt"
    echo
fi

# ─── MITOMAP ─────────────────────────────────────────────────────────────────
if [[ $DO_MITOMAP -eq 1 ]]; then
    echo "=== MITOMAP Disease Mutations ==="
    echo
    echo "MITOMAP does not provide a direct bulk download URL."
    echo "Please download the disease mutation table manually:"
    echo
    echo "  1. Visit https://www.mitomap.org/MITOMAP/MutationsCodingControl"
    echo "  2. Click 'Export as CSV' or 'Export as TSV'"
    echo "  3. Save as: $OUT_DIR/MITOMAP_Disease_Mutations.csv"
    echo
    echo "Then run:"
    echo "  python3 $SCRIPT_DIR/prepare_mitomap.py $OUT_DIR/MITOMAP_Disease_Mutations.csv --out-dir $OUT_DIR"
    echo
    MITOMAP_FILE="$OUT_DIR/MITOMAP_Disease_Mutations.csv"
    if [[ -f "$MITOMAP_FILE" ]]; then
        echo "Found existing file: $MITOMAP_FILE — converting..."
        python3 "$SCRIPT_DIR/prepare_mitomap.py" "$MITOMAP_FILE" --out-dir "$OUT_DIR"
        echo "Done: $OUT_DIR/mitomap_disease.txt"
    else
        echo "(Skipping conversion — file not yet downloaded)"
    fi
    echo
fi

# ─── MitoTip ─────────────────────────────────────────────────────────────────
if [[ $DO_MITOTIP -eq 1 ]]; then
    echo "=== MitoTip tRNA Pathogenicity Scores ==="
    MITOTIP_FILE="$OUT_DIR/mitotip_predictions.txt"

    # MitoTip predictions table is hosted on the MITOMAP server
    MITOTIP_URL="https://www.mitomap.org/downloads/mitotip_predictions.txt"

    if [[ ! -f "$MITOTIP_FILE" ]]; then
        echo "Downloading MitoTip predictions..."
        if wget -c -O "$MITOTIP_FILE" "$MITOTIP_URL"; then
            echo "Downloaded: $MITOTIP_FILE"
        else
            rm -f "$MITOTIP_FILE"
            echo "Direct download failed. Please download manually:"
            echo "  wget -O $MITOTIP_FILE '$MITOTIP_URL'"
            echo "  OR visit https://www.mitomap.org/cgi-bin/mitotip.cgi"
        fi
    else
        echo "Already downloaded: $MITOTIP_FILE"
    fi

    if [[ -f "$MITOTIP_FILE" ]] && [[ $(wc -l < "$MITOTIP_FILE") -gt 1 ]]; then
        echo "Converting to VarNova MtDb format..."
        python3 "$SCRIPT_DIR/prepare_mitotip.py" "$MITOTIP_FILE" --out-dir "$OUT_DIR"
        echo "Done: $OUT_DIR/mitotip_scores.txt"
    elif [[ -f "$MITOTIP_FILE" ]]; then
        echo "File appears empty or invalid — skipping conversion"
        rm -f "$MITOTIP_FILE"
    fi
    echo
fi

# ─── PON-mt-tRNA ─────────────────────────────────────────────────────────────
if [[ $DO_PON_MTRNA -eq 1 ]]; then
    echo "=== PON-mt-tRNA Predictions ==="
    echo
    echo "PON-mt-tRNA requires registration or a manual download."
    echo "Please obtain the 'all mutations' file from:"
    echo "  http://structure.bmc.lu.se/PON-mt-tRNA/"
    echo
    echo "Save as: $OUT_DIR/pon_mtrna_all_mutations.txt"
    echo
    echo "Then run:"
    echo "  python3 $SCRIPT_DIR/prepare_pon_mtrna.py $OUT_DIR/pon_mtrna_all_mutations.txt --out-dir $OUT_DIR"
    echo
    PON_FILE="$OUT_DIR/pon_mtrna_all_mutations.txt"
    if [[ -f "$PON_FILE" ]]; then
        echo "Found existing file: $PON_FILE — converting..."
        python3 "$SCRIPT_DIR/prepare_pon_mtrna.py" "$PON_FILE" --out-dir "$OUT_DIR"
        echo "Done: $OUT_DIR/pon_mtrna.txt"
    else
        echo "(Skipping conversion — file not yet downloaded)"
    fi
    echo
fi

# ─── Summary ─────────────────────────────────────────────────────────────────
echo "=== Phase 4 MT database status in $OUT_DIR ==="
for f in gnomad_mt_v31.txt mitomap_disease.txt mitotip_scores.txt pon_mtrna.txt; do
    fp="$OUT_DIR/$f"
    if [[ -f "$fp" ]]; then
        lines=$(wc -l < "$fp")
        printf "  %-30s %s lines\n" "$f" "$lines"
    else
        printf "  %-30s MISSING\n" "$f"
    fi
done
echo
echo "Example varnova command:"
echo "  varnova table input.vcf \\"
echo "    --split-output \\"
echo "    --gnomad-mt-db  $OUT_DIR/gnomad_mt_v31.txt \\"
echo "    --mitomap-db    $OUT_DIR/mitomap_disease.txt \\"
echo "    --mitotip-db    $OUT_DIR/mitotip_scores.txt \\"
echo "    --pon-mtrna-db  $OUT_DIR/pon_mtrna.txt"
