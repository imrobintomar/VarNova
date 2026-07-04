#!/usr/bin/env bash
# Download and prepare Phase 5 extended SNV databases for VarNova.
#
# Databases:
#   --alphamissense  AlphaMissense standalone scores (~4 GB; via Zenodo)
#   --eve            EVE missense scores (manual download required)
#   --civic          CIViC somatic evidence (~20 MB; nightly build)
#   --alfa           NCBI ALFA population frequencies (large; per-chrom)
#   --spliceai       SpliceAI masked delta scores (see phase2 script)
#   --all            AlphaMissense + CIViC (auto-downloadable DBs only)
#
# Usage:
#   ./download_phase5_dbs.sh --alphamissense --civic --out-dir humandb/
#   ./download_phase5_dbs.sh --all --out-dir humandb/

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="humandb"
DO_ALPHA=0
DO_EVE=0
DO_CIVIC=0
DO_ALFA=0
DO_SPLICEAI=0

usage() {
    grep '^#' "$0" | grep -v '^#!/' | sed 's/^# //' | sed 's/^#//'
    exit 0
}

while [[ $# -gt 0 ]]; do
    case $1 in
        --alphamissense) DO_ALPHA=1 ;;
        --eve)           DO_EVE=1 ;;
        --civic)         DO_CIVIC=1 ;;
        --alfa)          DO_ALFA=1 ;;
        --spliceai)      DO_SPLICEAI=1 ;;
        --all)           DO_ALPHA=1; DO_CIVIC=1 ;;
        --out-dir)       OUT_DIR="$2"; shift ;;
        --out-dir=*)     OUT_DIR="${1#*=}" ;;
        -h|--help)       usage ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
    shift
done

if [[ $DO_ALPHA -eq 0 && $DO_EVE -eq 0 && $DO_CIVIC -eq 0 && $DO_ALFA -eq 0 && $DO_SPLICEAI -eq 0 ]]; then
    usage
fi

mkdir -p "$OUT_DIR"

# ─── AlphaMissense ────────────────────────────────────────────────────────────
if [[ $DO_ALPHA -eq 1 ]]; then
    echo "=== AlphaMissense standalone ==="
    # Zenodo record 8208688 — hg38 TSV (~4 GB compressed)
    AM_URL="https://zenodo.org/records/8208688/files/AlphaMissense_hg38.tsv.gz"
    AM_FILE="$OUT_DIR/AlphaMissense_hg38.tsv.gz"

    if [[ ! -f "$AM_FILE" ]]; then
        echo "Downloading AlphaMissense hg38 TSV (~4 GB)..."
        if command -v aria2c &>/dev/null; then
            aria2c -x 8 -s 8 -o "$AM_FILE" "$AM_URL"
        else
            wget -c -O "$AM_FILE" "$AM_URL"
        fi
    else
        echo "Already downloaded: $AM_FILE"
    fi

    if [[ -f "$AM_FILE" ]]; then
        echo "Converting to VarNova filter-db format..."
        python3 "$SCRIPT_DIR/prepare_alphamissense.py" "$AM_FILE" --out-dir "$OUT_DIR"
        echo "Done: $OUT_DIR/hg38_alphamissense.txt"
    fi
    echo

    # Index for faster lookup (ANNOVAR-style .idx)
    AM_OUT="$OUT_DIR/hg38_alphamissense.txt"
    if [[ -f "$AM_OUT" ]]; then
        echo "Sorting output for ANNOVAR-style indexing..."
        sort -k1,1 -k2,2n -k3,3n "$AM_OUT" -o "$AM_OUT.sorted"
        mv "$AM_OUT.sorted" "$AM_OUT"
        echo "Note: run 'varnova index $AM_OUT' to build a binary index for faster lookup"
    fi
fi

# ─── EVE ─────────────────────────────────────────────────────────────────────
if [[ $DO_EVE -eq 1 ]]; then
    echo "=== EVE missense pathogenicity scores ==="
    echo
    echo "EVE data is available from: https://evemodel.org/download/protein"
    echo
    echo "Option 1 (recommended): Download a pre-mapped VCF/TSV from OpenCravat or similar:"
    echo "  python3 $SCRIPT_DIR/prepare_eve.py eve_hg38_mapped.tsv.gz --mode mapped --out-dir $OUT_DIR"
    echo
    echo "Option 2: Download per-gene CSVs from evemodel.org, then provide a coordinate map:"
    echo "  python3 $SCRIPT_DIR/prepare_eve.py eve_gene_csvs/ --mode genes \\"
    echo "    --coord-map hg38_eve_coords.tsv --out-dir $OUT_DIR"
    echo
    EVE_FILE="$OUT_DIR/hg38_eve.txt"
    if [[ -f "$EVE_FILE" ]]; then
        echo "Found existing: $EVE_FILE ($(wc -l < "$EVE_FILE") lines)"
    else
        echo "(EVE output not yet present — download and convert manually)"
    fi
    echo
fi

# ─── CIViC ───────────────────────────────────────────────────────────────────
if [[ $DO_CIVIC -eq 1 ]]; then
    echo "=== CIViC clinical variant evidence ==="
    CIVIC_URL="https://civicdb.org/downloads/nightly/nightly-ClinicalEvidenceSummaries.tsv"
    CIVIC_FILE="$OUT_DIR/nightly-ClinicalEvidenceSummaries.tsv"

    if [[ ! -f "$CIVIC_FILE" ]] || [[ $(find "$CIVIC_FILE" -mtime +7 2>/dev/null | wc -l) -gt 0 ]]; then
        echo "Downloading CIViC nightly evidence summaries..."
        wget -O "$CIVIC_FILE" "$CIVIC_URL"
    else
        echo "Using cached CIViC file (< 7 days old): $CIVIC_FILE"
    fi

    if [[ -f "$CIVIC_FILE" ]] && [[ $(wc -l < "$CIVIC_FILE") -gt 1 ]]; then
        echo "Converting to VarNova filter-db format..."
        python3 "$SCRIPT_DIR/prepare_civic.py" "$CIVIC_FILE" --out-dir "$OUT_DIR"
        echo "Done: $OUT_DIR/hg38_civic.txt"
    fi
    echo
fi

# ─── ALFA ────────────────────────────────────────────────────────────────────
if [[ $DO_ALFA -eq 1 ]]; then
    echo "=== NCBI ALFA population frequencies ==="
    echo
    echo "ALFA is large (2+ GB per chromosome). Download from NCBI FTP:"
    echo "  https://ftp.ncbi.nlm.nih.gov/snp/population_frequency/latest_release/"
    echo
    echo "For a minimal set, download the combined file (all autosomes ~120 GB unpacked):"
    echo "  wget -P $OUT_DIR https://ftp.ncbi.nlm.nih.gov/snp/population_frequency/latest_release/ALFA_allFrequency.vcf.gz"
    echo
    echo "Then convert:"
    echo "  python3 $SCRIPT_DIR/prepare_alfa.py $OUT_DIR/ALFA_allFrequency.vcf.gz --out-dir $OUT_DIR"
    echo
    echo "Tip: if gnomAD v4.1 is already loaded, ALFA is redundant for most use cases."
    echo

    ALFA_FILES=("$OUT_DIR"/ALFA_*.vcf.gz)
    if [[ -f "${ALFA_FILES[0]}" ]]; then
        echo "Found ALFA VCF files — converting..."
        python3 "$SCRIPT_DIR/prepare_alfa.py" "${ALFA_FILES[@]}" --out-dir "$OUT_DIR"
        echo "Done: $OUT_DIR/hg38_alfa.txt"
    else
        echo "(No ALFA VCF files found in $OUT_DIR)"
    fi
    echo
fi

# ─── SpliceAI ────────────────────────────────────────────────────────────────
if [[ $DO_SPLICEAI -eq 1 ]]; then
    echo "=== SpliceAI delta scores ==="
    echo "SpliceAI preparation is handled by Phase 2 script:"
    echo "  ./scripts/download_phase2_dbs.sh --spliceai --out-dir $OUT_DIR"
    echo
fi

# ─── Summary ─────────────────────────────────────────────────────────────────
echo "=== Phase 5 database status in $OUT_DIR ==="
for f in hg38_alphamissense.txt hg38_eve.txt hg38_civic.txt hg38_alfa.txt \
          hg38_spliceai_masked.txt; do
    fp="$OUT_DIR/$f"
    if [[ -f "$fp" ]]; then
        lines=$(wc -l < "$fp")
        printf "  %-35s %s lines\n" "$f" "$lines"
    else
        printf "  %-35s MISSING\n" "$f"
    fi
done
echo
echo "Example varnova command with Phase 5 databases:"
echo "  varnova table input.vcf \\"
echo "    --split-output \\"
echo "    --filter-db humandb/hg38_gnomad41_exome.txt \\"
echo "    --filter-db humandb/hg38_clinvar_20260606.txt \\"
echo "    --filter-db humandb/hg38_dbnsfp47a.txt \\"
echo "    --filter-db humandb/hg38_spliceai_masked.txt \\"
echo "    --filter-db humandb/hg38_eve.txt \\"
echo "    --db-columns AF \\"
echo "    --db-columns CLNSIG,CLNDN \\"
echo "    --db-columns SIFT_score,Polyphen2_HDIV_score,CADD_phred,REVEL_score,AlphaMissense_score \\"
echo "    --db-columns max_delta \\"
echo "    --db-columns EVE_score,EVE_class"
echo
echo "For somatic analysis with VICC tier I/II:"
echo "  varnova table input.vcf --split-output --somatic \\"
echo "    --filter-db humandb/hg38_gnomad41_exome.txt \\"
echo "    --filter-db humandb/hg38_Cosmic_GenomeScreensMutant_v100.txt \\"
echo "    --filter-db humandb/hg38_civic.txt \\"
echo "    --db-columns AF --db-columns COUNT --db-columns evidence_level,evidence_type,drugs"
