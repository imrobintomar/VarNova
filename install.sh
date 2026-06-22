#!/usr/bin/env bash
# VarNova installer — Linux x86_64
set -e

VERSION="${1:-latest}"
INSTALL_DIR="${INSTALL_DIR:-$HOME/.local/bin}"
URL="https://github.com/imrobintomar/VarNova/releases/latest/download/varnova-linux-x86_64.tar.gz"

echo "Installing VarNova..."
mkdir -p "$INSTALL_DIR"
wget -q --show-progress -O /tmp/varnova.tar.gz "$URL"
tar -xzf /tmp/varnova.tar.gz -C "$INSTALL_DIR"
chmod +x "$INSTALL_DIR/varnova"
rm -f /tmp/varnova.tar.gz

# Add to PATH if needed
if ! echo "$PATH" | grep -q "$INSTALL_DIR"; then
    echo "export PATH=\"$INSTALL_DIR:\$PATH\"" >> "$HOME/.bashrc"
    export PATH="$INSTALL_DIR:$PATH"
fi

echo ""
echo "VarNova installed successfully!"
"$INSTALL_DIR/varnova" --version
echo ""
echo "Quick start:"
echo "  varnova download --list"
echo "  varnova download --db-dir humandb/ refGene gnomad41_exome clinvar"
echo "  varnova table -i sample.vcf --gene-db humandb/hg38_refGene.txt --out-dir results/"
