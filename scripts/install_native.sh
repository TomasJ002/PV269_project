#!/usr/bin/env bash
set -euo pipefail

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV="$PROJECT/.venv"
BIN="$VENV/bin"
SRC="$PROJECT/tools/src"
DL="$PROJECT/tools/downloads"

[[ -x "$BIN/python" ]] || {
    echo "ERROR: Create the Python venv first."
    exit 1
}

mkdir -p "$SRC" "$DL"
source "$BIN/activate"

download() {
    curl -fL --retry 3 "$1" -o "$2"
}

echo "=== 1. SeqKit ==="

download \
  "https://github.com/shenwei356/seqkit/releases/download/v2.14.0/seqkit_linux_amd64.tar.gz" \
  "$DL/seqkit.tar.gz"

tar -xzf "$DL/seqkit.tar.gz" -C "$BIN" seqkit
chmod +x "$BIN/seqkit"


echo "=== 2. minimap2 ==="

download \
  "https://github.com/lh3/minimap2/releases/download/v2.31/minimap2-2.31_x64-linux.tar.bz2" \
  "$DL/minimap2.tar.bz2"

tar -xjf "$DL/minimap2.tar.bz2" -C "$SRC"

MM2="$SRC/minimap2-2.31_x64-linux"

install -m755 "$MM2/minimap2" "$BIN/minimap2"
install -m755 "$MM2/k8" "$BIN/k8"
install -m644 "$MM2/paftools.js" "$BIN/paftools.js"


echo "=== 3. BEDTools ==="

download \
  "https://github.com/arq5x/bedtools2/releases/download/v2.31.1/bedtools-2.31.1.tar.gz" \
  "$DL/bedtools.tar.gz"

tar -xzf "$DL/bedtools.tar.gz" -C "$SRC"

make -C "$SRC/bedtools2" -j4

install -m755 "$SRC/bedtools2/bin/bedtools" \
  "$BIN/bedtools"


echo "=== 4. SAMtools + HTSlib ==="

download \
  "https://github.com/samtools/samtools/releases/download/1.25/samtools-1.25.tar.bz2" \
  "$DL/samtools.tar.bz2"

tar -xjf "$DL/samtools.tar.bz2" -C "$SRC"

(
    cd "$SRC/samtools-1.25"

    ./configure \
      --prefix="$VENV" \
      --without-curses \
      --disable-libcurl \
      --disable-bz2 \
      --disable-lzma

    make -j4
    make install install-htslib
)


echo "=== 5. BCFtools ==="

download \
  "https://github.com/samtools/bcftools/releases/download/1.25/bcftools-1.25.tar.bz2" \
  "$DL/bcftools.tar.bz2"

tar -xjf "$DL/bcftools.tar.bz2" -C "$SRC"

(
    cd "$SRC/bcftools-1.25"

    ./configure \
      --prefix="$VENV" \
      --disable-libcurl \
      --disable-bz2 \
      --disable-lzma

    make -j4
    make install
)


echo "=== 6. Compleasm + Miniprot + HMMER ==="

download \
  "https://github.com/huangnengCSU/compleasm/releases/download/v0.2.10/compleasm-0.2.10_x64-linux.tar.bz2" \
  "$DL/compleasm.tar.bz2"

tar -xjf "$DL/compleasm.tar.bz2" -C "$PROJECT/tools"

KIT="$PROJECT/tools/compleasm_kit"

cat > "$BIN/compleasm" <<EOF
#!/bin/bash
exec "$BIN/python" "$KIT/compleasm.py" "\$@"
EOF

chmod +x "$BIN/compleasm"

# Expose bundled executables inside the venv
for tool in miniprot hmmsearch; do
    toolpath=$(find "$KIT" -type f -name "$tool" \
        -print -quit)

    if [[ -n "$toolpath" ]]; then
        install -m755 "$toolpath" "$BIN/$tool"
    else
        echo "WARNING: $tool not found in Compleasm kit."
    fi
done

echo "=== Installation complete ==="
