#!/usr/bin/env bash
# Supplementary Data (Supplementary Tables 1-12) of Maretty et al., Nat Med 2025, doi:10.1038/s41591-024-03355-2
# (open access, CC BY 4.0). Saved as supp.xlsx next to this script; not tracked.
set -euo pipefail
cd "$(dirname "$0")"
URL="https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-024-03355-2/MediaObjects/41591_2024_3355_MOESM3_ESM.xlsx"
curl -sSL -o supp.xlsx "$URL"
echo "0b871e4de4a1c1eddfdddb62568565bd  supp.xlsx" | md5sum -c -
