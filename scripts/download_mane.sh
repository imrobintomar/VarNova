#!/usr/bin/env bash
# Download MANE Select transcript list from NCBI
# Stored in ~/varnova_db/phenotype/mane_select.tsv
set -uo pipefail
OUTDIR="${1:-$HOME/varnova_db}"
mkdir -p "$OUTDIR"
echo "Downloading MANE Select transcript list..."
wget -q --show-progress -O "$OUTDIR/MANE.GRCh38.v1.3.summary.txt.gz" \
  "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.3/MANE.GRCh38.v1.3.summary.txt.gz"
gunzip -f "$OUTDIR/MANE.GRCh38.v1.3.summary.txt.gz"
echo "MANE Select: $(grep -c 'MANE Select' $OUTDIR/MANE.GRCh38.v1.3.summary.txt) transcripts"
echo "Stored: $OUTDIR/MANE.GRCh38.v1.3.summary.txt"
