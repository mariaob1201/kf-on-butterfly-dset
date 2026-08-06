#!/usr/bin/env bash
# Downloads the dataset behind Henry et al. 2025 (Sci Data),
# "Twenty years (2000-2020) of butterfly monitoring data in the contiguous
# United States" - https://www.nature.com/articles/s41597-025-05513-8
#
# FigShare record: https://doi.org/10.6084/m9.figshare.27934602
set -euo pipefail

DEST="data"
ZIP="$DEST/butterfly-data-paper-slim.zip"
URL="https://ndownloader.figshare.com/files/50896473"

mkdir -p "$DEST"
curl -L -o "$ZIP" "$URL"
unzip -o -q "$ZIP" -d "$DEST/butterfly-data-paper-slim"

echo "Main data file: $DEST/butterfly-data-paper-slim/butterfly-data-paper-slim/4_res/complete-share.csv"
