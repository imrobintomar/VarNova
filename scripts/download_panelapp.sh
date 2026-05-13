#!/usr/bin/env bash
# Download Genomics England PanelApp gene panels
# Stores as ~/varnova_db/phenotype/panelapp_genes.tsv
# Format: gene_symbol TAB panel_id TAB panel_name TAB evidence_level TAB moi

set -uo pipefail

OUTDIR="${1:-$HOME/varnova_db/phenotype}"
OUTFILE="$OUTDIR/panelapp_genes.tsv"
mkdir -p "$OUTDIR"

log() { echo "[$(date '+%H:%M:%S')] $*"; }

log "Downloading PanelApp gene panels (Genomics England)..."
log "This downloads all 400+ clinical panels (~30 MB total)"

# Write header
echo -e "gene_symbol\tpanel_id\tpanel_name\tevidence_level\tinheritance\tphenotypes" > "$OUTFILE"

PAGE=1
TOTAL=0

while true; do
    URL="https://panelapp.genomicsengland.co.uk/api/v1/genes/?format=json&page=$PAGE&page_size=1000"
    RESP=$(curl -s --max-time 30 "$URL" 2>/dev/null)

    if [[ -z "$RESP" || "$RESP" == *"error"* ]]; then
        log "Page $PAGE: request failed or error"
        break
    fi

    # Parse JSON with python3 (no extra deps)
    COUNT=$(echo "$RESP" | python3 -c "
import sys, json
data = json.load(sys.stdin)
results = data.get('results', [])
for r in results:
    gene = r.get('gene_data', {}).get('hgnc_symbol', '').strip()
    if not gene: continue
    panel = r.get('panel', {})
    panel_id   = str(panel.get('id', ''))
    panel_name = panel.get('name', '').replace('\t',' ').replace('\n',' ')
    level      = r.get('confidence_level', '').strip()
    moi        = r.get('mode_of_inheritance', '').replace('\t',' ').strip()
    pheno      = ';'.join(r.get('phenotypes', []))[:100].replace('\t',' ')
    # only Green (level 3) and Amber (level 2) genes
    if level in ('2','3'):
        print(f'{gene}\t{panel_id}\t{panel_name}\t{level}\t{moi}\t{pheno}')
print(f'COUNT:{len(results)}', file=sys.stderr)
" >> "$OUTFILE" 2>/tmp/panelapp_count.txt

    COUNT_VAL=$(cat /tmp/panelapp_count.txt | grep "COUNT:" | cut -d: -f2)
    [[ -z "$COUNT_VAL" || "$COUNT_VAL" -eq "0" ]] && break

    TOTAL=$((TOTAL + COUNT_VAL))
    log "  Page $PAGE: $COUNT_VAL genes (total so far: $TOTAL)"

    # Check if next page exists
    HAS_NEXT=$(echo "$RESP" | python3 -c "
import sys,json
d=json.load(sys.stdin)
print('yes' if d.get('next') else 'no')
" 2>/dev/null)
    [[ "$HAS_NEXT" == "no" ]] && break
    PAGE=$((PAGE + 1))
done

log "Done: $TOTAL gene-panel associations → $OUTFILE"
wc -l "$OUTFILE"
