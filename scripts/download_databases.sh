#!/usr/bin/env bash
# =============================================================================
# VarNova Database Downloader
# Downloads latest gene and filter databases for hg38
#
# Usage:
#   bash download_databases.sh --db-dir /path/to/humandb [--genome hg38] [--threads 8]
#   bash download_databases.sh --db-dir /path/to/humandb --list        # show what's available
#   bash download_databases.sh --db-dir /path/to/humandb --check       # check for updates only
# =============================================================================

set -uo pipefail

# ── Defaults ─────────────────────────────────────────────────────────────────

DB_DIR=""
GENOME="hg38"
THREADS=8
MODE="download"   # download | check | list

# ── Parse args ────────────────────────────────────────────────────────────────

while [[ $# -gt 0 ]]; do
    case $1 in
        --db-dir)   DB_DIR="$2";   shift 2 ;;
        --genome)   GENOME="$2";   shift 2 ;;
        --threads)  THREADS="$2";  shift 2 ;;
        --check)    MODE="check";  shift ;;
        --list)     MODE="list";   shift ;;
        *) echo "Unknown argument: $1"; exit 1 ;;
    esac
done

[[ -z "$DB_DIR" ]] && { echo "ERROR: --db-dir required"; exit 1; }
mkdir -p "$DB_DIR"

VERSION_FILE="$DB_DIR/.varnova_db_versions.tsv"
LOG="$DB_DIR/varnova_download.log"

log() { echo "[$(date '+%Y-%m-%d %H:%M')] $*" | tee -a "$LOG"; }

# ── Database registry ─────────────────────────────────────────────────────────
# Format: name | description | source | url_template | check_url | category
# {GENOME} is replaced by --genome value

declare -A DB_DESC DB_SOURCE DB_URL DB_CHECK_URL DB_CAT

register() {
    local name="$1"; shift
    DB_DESC["$name"]="$1";   shift
    DB_SOURCE["$name"]="$1"; shift
    DB_URL["$name"]="$1";    shift
    DB_CHECK_URL["$name"]="$1"; shift
    DB_CAT["$name"]="$1"
}

# ── Gene databases ────────────────────────────────────────────────────────────
register "refGene" \
    "NCBI RefSeq gene definitions + mRNA FASTA" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_refGene.txt.gz
     http://www.openbioinformatics.org/annovar/download/{GENOME}_refGeneMrna.fa.gz" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_refGeneVersion.txt" \
    "gene"

register "ensGene" \
    "Ensembl gene definitions + mRNA FASTA" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_ensGene.txt.gz
     http://www.openbioinformatics.org/annovar/download/{GENOME}_ensGeneMrna.fa.gz" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_ensGene.txt.gz" \
    "gene"

# ── Population frequency ──────────────────────────────────────────────────────
register "gnomad41_exome" \
    "gnomAD v4.1 exome allele frequencies (all populations)" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_gnomad41_exome.txt.gz
     http://www.openbioinformatics.org/annovar/download/{GENOME}_gnomad41_exome.txt.idx.gz" \
    "https://gnomad.broadinstitute.org/news"  \
    "population"

register "gnomad41_genome" \
    "gnomAD v4.1 genome allele frequencies (96 GB)" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_gnomad41_genome.txt.gz" \
    "https://gnomad.broadinstitute.org/news" \
    "population"

# ── Clinical ──────────────────────────────────────────────────────────────────
register "clinvar" \
    "ClinVar clinical significance (updated monthly)" \
    "NCBI_FTP" \
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz" \
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/" \
    "clinical"

register "intervar" \
    "InterVar ACMG/AMP 2015 classification" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_intervar_20180118.txt.gz
     http://www.openbioinformatics.org/annovar/download/{GENOME}_intervar_20180118.txt.idx.gz" \
    "" \
    "clinical"

# ── Variant IDs ───────────────────────────────────────────────────────────────
register "avsnp" \
    "dbSNP variant IDs (rsIDs) - latest build" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_avsnp151.txt.gz
     http://www.openbioinformatics.org/annovar/download/{GENOME}_avsnp151.txt.idx.gz" \
    "https://ftp.ncbi.nlm.nih.gov/snp/latest_release/" \
    "id"

# ── Functional scores ─────────────────────────────────────────────────────────
register "dbnsfp" \
    "dbNSFP v4.7a — 60+ functional scores (SIFT, PolyPhen2, CADD, REVEL, AlphaMissense…)" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_dbnsfp47a.txt.gz
     http://www.openbioinformatics.org/annovar/download/{GENOME}_dbnsfp47a.txt.idx.gz" \
    "https://sites.google.com/site/jpopgen/dbNSFP" \
    "score"

register "dbscsnv" \
    "dbscSNV splicing variant functional scores" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_dbscsnv11.txt.gz
     http://www.openbioinformatics.org/annovar/download/{GENOME}_dbscsnv11.txt.idx.gz" \
    "" \
    "score"

# ── Somatic ───────────────────────────────────────────────────────────────────
register "cosmic" \
    "COSMIC v100 somatic mutations (coding + non-coding)" \
    "ANNOVAR" \
    "http://www.openbioinformatics.org/annovar/download/{GENOME}_Cosmic_GenomeScreensMutant_v100.txt.gz
     http://www.openbioinformatics.org/annovar/download/{GENOME}_Cosmic_GenomeScreensMutant_v100.txt.idx.gz" \
    "https://cancer.sanger.ac.uk/cosmic/download" \
    "somatic"

# ── List mode ─────────────────────────────────────────────────────────────────

list_databases() {
    printf "\n%-15s %-12s %s\n" "Database" "Category" "Description"
    printf "%-15s %-12s %s\n" "--------" "--------" "-----------"
    for name in "${!DB_DESC[@]}"; do
        printf "%-15s %-12s %s\n" "$name" "${DB_CAT[$name]}" "${DB_DESC[$name]}"
    done | sort
    echo ""
    echo "Usage: --db-dir /path [--genome hg38] [--only gene,clinvar,dbnsfp]"
}

[[ "$MODE" == "list" ]] && { list_databases; exit 0; }

# ── Version tracking helpers ──────────────────────────────────────────────────

get_local_version() {
    local name="$1"
    [[ -f "$VERSION_FILE" ]] && grep "^${name}\t" "$VERSION_FILE" | cut -f2 || echo "not_installed"
}

set_local_version() {
    local name="$1" version="$2"
    touch "$VERSION_FILE"
    # remove old entry, append new
    grep -v "^${name}\t" "$VERSION_FILE" > /tmp/vn_ver_tmp.tsv 2>/dev/null || true
    echo -e "${name}\t${version}\t$(date '+%Y-%m-%d')" >> /tmp/vn_ver_tmp.tsv
    mv /tmp/vn_ver_tmp.tsv "$VERSION_FILE"
}

# ── Check for updates ─────────────────────────────────────────────────────────

check_clinvar_update() {
    # ClinVar releases monthly — check FTP for latest date in filename
    local latest
    latest=$(curl -s "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/" 2>/dev/null | \
             grep -oP 'clinvar_\d{8}\.vcf\.gz' | sort | tail -1 | grep -oP '\d{8}' || echo "unknown")
    echo "$latest"
}

check_updates() {
    echo ""
    echo "Checking for database updates..."
    echo ""

    local current_clinvar; current_clinvar=$(get_local_version "clinvar")
    local latest_clinvar;  latest_clinvar=$(check_clinvar_update)

    printf "%-20s %-20s %-20s %s\n" "Database" "Installed" "Latest" "Status"
    printf "%-20s %-20s %-20s %s\n" "--------" "---------" "------" "------"

    for name in "${!DB_DESC[@]}"; do
        local installed; installed=$(get_local_version "$name")
        local txt_file
        txt_file=$(ls "${DB_DIR}"/${GENOME}_${name}*.txt 2>/dev/null | head -1)
        if [[ -n "$txt_file" ]]; then
            local file_date; file_date=$(date -r "$txt_file" '+%Y-%m-%d')
            printf "%-20s %-20s %-20s %s\n" "$name" "$file_date" "check website" "Installed"
        else
            printf "%-20s %-20s %-20s %s\n" "$name" "NOT INSTALLED" "-" "⚠ Missing"
        fi
    done

    echo ""
    echo "ClinVar latest on NCBI: $latest_clinvar"
    [[ "$current_clinvar" != "$latest_clinvar" && "$latest_clinvar" != "unknown" ]] && \
        echo "  → ClinVar update available: $current_clinvar → $latest_clinvar"
}

[[ "$MODE" == "check" ]] && { check_updates; exit 0; }

# ── Download ──────────────────────────────────────────────────────────────────

download_and_index() {
    local name="$1"
    local urls="${DB_URL[$name]}"

    log "Downloading: $name (${DB_CAT[$name]}) — ${DB_DESC[$name]}"

    for url_template in $urls; do
        local url="${url_template//\{GENOME\}/$GENOME}"
        local filename; filename=$(basename "$url")
        local dest="$DB_DIR/$filename"

        if [[ -f "${dest%.gz}" ]]; then
            log "  Already exists: ${dest%.gz} — skipping"
            continue
        fi

        log "  Fetching: $url"
        wget -q --show-progress -O "$dest" "$url" 2>&1 | tail -1 || {
            log "  WARNING: failed to download $url"
            continue
        }

        # decompress
        if [[ "$dest" == *.gz ]]; then
            log "  Decompressing: $filename"
            gunzip -f "$dest"
        fi
    done

    set_local_version "$name" "$(date '+%Y%m%d')"
    log "  Done: $name"
}

# ── Main download loop ─────────────────────────────────────────────────────────

echo ""
log "============================================="
log "VarNova Database Downloader"
log "Genome   : $GENOME"
log "DB dir   : $DB_DIR"
log "============================================="

DBS_TO_DOWNLOAD=("${!DB_DESC[@]}")

for name in "${DBS_TO_DOWNLOAD[@]}"; do
    download_and_index "$name"
done

log "============================================="
log "All downloads complete"
log "Versions recorded: $VERSION_FILE"
log "============================================="
