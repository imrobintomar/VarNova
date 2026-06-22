#!/usr/bin/env bash
# Download Genomics England PanelApp gene panels
# Stores as ~/varnova_db/phenotype/panelapp_genes.tsv
# Format: gene_symbol TAB panel_id TAB panel_name TAB evidence_level TAB moi TAB phenotypes

set -uo pipefail

OUTDIR="${1:-$HOME/varnova_db/phenotype}"
OUTFILE="$OUTDIR/panelapp_genes.tsv"
START_PAGE="${2:-1}"
mkdir -p "$OUTDIR"

log() { echo "[$(date '+%H:%M:%S')] $*"; }

log "Downloading PanelApp gene panels (Genomics England)..."
log "This downloads all 400+ clinical panels (~30 MB total)"

if [[ "$START_PAGE" -eq 1 ]]; then
    # Write header (fresh run)
    printf 'gene_symbol\tpanel_id\tpanel_name\tevidence_level\tinheritance\tphenotypes\n' > "$OUTFILE"
else
    log "Resuming from page $START_PAGE, appending to $OUTFILE"
fi

PARSE_PAGE="$(mktemp)"
cat > "$PARSE_PAGE" <<'PYEOF'
import sys, json
data = json.load(sys.stdin)
results = data.get('results', [])
for r in results:
    gene_data = r.get('gene_data') or {}
    gene = (gene_data.get('hgnc_symbol') or '').strip()
    if not gene:
        continue
    panel = r.get('panel') or {}
    panel_id   = str(panel.get('id', ''))
    panel_name = (panel.get('name') or '').replace('\t', ' ').replace('\n', ' ')
    level      = str(r.get('confidence_level', '')).strip()
    moi        = (r.get('mode_of_inheritance') or '').replace('\t', ' ').strip()
    pheno      = ';'.join(p for p in (r.get('phenotypes') or []) if p)[:100].replace('\t', ' ')
    if level in ('2', '3'):
        print(f'{gene}\t{panel_id}\t{panel_name}\t{level}\t{moi}\t{pheno}')
print(f'COUNT:{len(results)}', file=sys.stderr)
PYEOF

CHECK_NEXT="$(mktemp)"
cat > "$CHECK_NEXT" <<'PYEOF'
import sys, json
d = json.load(sys.stdin)
print('yes' if d.get('next') else 'no')
PYEOF

PAGE="$START_PAGE"
TOTAL=0

while true; do
    URL="https://panelapp.genomicsengland.co.uk/api/v1/genes/?format=json&page=$PAGE&page_size=100"
    RESP=""
    for attempt in 1 2 3 4 5; do
        RESP=$(curl -sf --max-time 30 "$URL" 2>/dev/null) && [[ -n "$RESP" ]] && break
        log "Page $PAGE: request failed (attempt $attempt), retrying..."
        sleep 3
    done

    if [[ -z "$RESP" ]]; then
        log "Page $PAGE: giving up after 5 attempts"
        break
    fi
    sleep 0.2

    COUNT_VAL=$(echo "$RESP" | python3 "$PARSE_PAGE" >> "$OUTFILE" 2>/tmp/panelapp_count.txt; grep "COUNT:" /tmp/panelapp_count.txt | cut -d: -f2)

    [[ -z "$COUNT_VAL" || "$COUNT_VAL" -eq "0" ]] && break

    TOTAL=$((TOTAL + COUNT_VAL))
    log "  Page $PAGE: $COUNT_VAL genes (total so far: $TOTAL)"

    HAS_NEXT=$(echo "$RESP" | python3 "$CHECK_NEXT" 2>/dev/null)
    [[ "$HAS_NEXT" == "no" ]] && break
    PAGE=$((PAGE + 1))
done

rm -f "$PARSE_PAGE" "$CHECK_NEXT"

log "Done: $TOTAL gene-panel associations → $OUTFILE"
wc -l "$OUTFILE"
