#!/bin/sh
set -eu
mkdir -p data/raw logs
file=data/raw/GSE66836_series_matrix.txt.gz
url=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE66nnn/GSE66836/matrix/GSE66836_series_matrix.txt.gz
if [ ! -f "$file" ]; then
  df -h .
  curl -fsSIL "$url" | tee logs/headers
  test "$(df -k . | awk 'END {print $4}')" -gt 5000000
  curl -fSL --retry 3 -C - "$url" -o "$file.part"
  echo "$(cut -d' ' -f1 configs/checksum)  $file.part" | shasum -a 256 -c -
  mv "$file.part" "$file"
fi
shasum -a 256 -c configs/checksum
