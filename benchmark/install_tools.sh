#!/usr/bin/env bash
# =============================================================================
# Install VEP and SnpEff for benchmarking
# =============================================================================

set -euo pipefail

INSTALL_DIR="/media/drprabudh/m3/varnova/benchmark/tools"
mkdir -p "$INSTALL_DIR"

# ── SnpEff ────────────────────────────────────────────────────────────────────

install_snpeff() {
    echo "Installing SnpEff..."
    cd "$INSTALL_DIR"
    wget -q "https://snpeff.blob.core.windows.net/versions/snpEff_latest_core.zip" \
         -O snpeff.zip
    unzip -q snpeff.zip
    # download GRCh38 database
    java -jar snpEff/snpEff.jar download GRCh38.99
    ln -sf "$INSTALL_DIR/snpEff/snpEff.jar" "$HOME/bin/snpEff.jar"
    echo "SnpEff installed: $INSTALL_DIR/snpEff/snpEff.jar"
}

# ── VEP ───────────────────────────────────────────────────────────────────────

install_vep() {
    echo "Installing Ensembl VEP..."
    cd "$INSTALL_DIR"

    # install via conda (easiest)
    conda install -y -c bioconda ensembl-vep 2>/dev/null || \
    pip install ensembl-vep 2>/dev/null || \
    {
        # manual install
        git clone https://github.com/Ensembl/ensembl-vep.git
        cd ensembl-vep
        perl INSTALL.pl --AUTO a --SPECIES homo_sapiens --ASSEMBLY GRCh38 \
             --NO_BIOPERL --NO_HTSLIB
        ln -sf "$INSTALL_DIR/ensembl-vep/vep" "$HOME/bin/vep"
    }
    echo "VEP installed"
}

# ── Menu ──────────────────────────────────────────────────────────────────────

echo "Which tools to install?"
echo "  1) SnpEff only"
echo "  2) VEP only"
echo "  3) Both"
read -rp "Choice [1/2/3]: " choice

case "$choice" in
    1) install_snpeff ;;
    2) install_vep ;;
    3) install_snpeff && install_vep ;;
    *) echo "Invalid choice"; exit 1 ;;
esac

echo ""
echo "Done. Now run:"
echo "  bash /media/drprabudh/m3/varnova/benchmark/benchmark.sh"
