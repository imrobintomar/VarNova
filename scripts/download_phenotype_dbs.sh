#!/usr/bin/env bash
# Download phenotype databases for VarNova default gene-disease annotation
# Run once — ~30 MB total, stored in ~/varnova_db/phenotype/

set -euo pipefail

PDIR="${1:-$HOME/varnova_db/phenotype}"
mkdir -p "$PDIR"
log() { echo "[$(date '+%H:%M:%S')] $*"; }

log "Downloading HPO phenotype_to_genes.txt..."
wget -q --show-progress -O "$PDIR/phenotype_to_genes.txt" \
  "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/phenotype_to_genes.txt"

log "Downloading HPO disease annotations (phenotype.hpoa)..."
wget -q --show-progress -O "$PDIR/phenotype.hpoa" \
  "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/phenotype.hpoa"

log "Downloading GenCC gene-disease classifications..."
wget -q --show-progress -O "$PDIR/gencc_submissions.tsv" \
  "https://search.thegencc.org/download/action/submissions-export-tsv"

log "Downloading ClinGen gene validity curations..."
wget -q --show-progress -O "$PDIR/clingen_gene_validity.csv" \
  "https://search.clinicalgenome.org/kb/gene-validity/download"

log "Done. Databases in: $PDIR"
ls -lh "$PDIR/"
echo ""
echo "Set phenotype DB path:"
echo "  export VARNOVA_PHENOTYPE_DB=$PDIR"
echo "  # Or use: varnova table --phenotype-db $PDIR ..."
