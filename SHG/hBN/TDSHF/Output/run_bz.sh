#!/usr/bin/env bash
set -euo pipefail

BASE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
OUTPUT_ROOT="${1:-${OUTPUT_ROOT:-$BASE/Output}}"
if (( $# > 0 )); then shift; fi

SELECTION=()
if (( $# > 0 )); then SELECTION=(--calcs "$@"); fi

python3 "$BASE/plot_bz.py" \
    --data "$BASE/Data/bz_maps.npz" \
    --output-root "$OUTPUT_ROOT" \
    --groups G0001,G0002,G0004 \
    --harmonic 2 \
    --component y \
    --plots signed local interband \
    "${SELECTION[@]}"
