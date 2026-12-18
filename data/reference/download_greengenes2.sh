#!/usr/bin/env bash
# Download the Greengenes2 2024.09 files used in this study into ./reference
# Source: https://ftp.microbio.me/greengenes_release/2024.09/
set -euo pipefail
BASE="https://ftp.microbio.me/greengenes_release/2024.09"
cd "$(dirname "$0")"
for f in 2024.09.backbone.full-length.fna.qza \
         2024.09.taxonomy.asv.nwk.qza \
         2024.09.phylogeny.id.nwk.qza; do
  [[ -s "$f" ]] && { echo "have $f"; continue; }
  wget -c "$BASE/$f" || { echo "Download failed for $f - check the release folder: $BASE/"; exit 1; }
done
ls -lh *.qza
