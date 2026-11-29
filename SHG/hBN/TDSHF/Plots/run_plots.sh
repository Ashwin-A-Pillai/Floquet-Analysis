#!/usr/bin/env bash
set -euo pipefail

BASE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$BASE"

DATA="$BASE/Data"
IMG="$BASE/Img"
CALC="FLQ_018"
COMPONENT="y"
GROUPS_TO_PLOT="G0001,G0002,G0004"
KPT=1

mkdir -p "$IMG"

COMMON=(--data "$DATA" --output "$BASE" --calc "$CALC" --component "$COMPONENT" --plot-only)

python3 "$BASE/resonance.py"          "${COMMON[@]}"
python3 "$BASE/bands.py"              "${COMMON[@]}"
python3 "$BASE/chi_complex.py"        "${COMMON[@]}" --groups "$GROUPS_TO_PLOT"
python3 "$BASE/chi_norm.py"           "${COMMON[@]}" --groups "$GROUPS_TO_PLOT"
python3 "$BASE/polarization.py"       "${COMMON[@]}"
python3 "$BASE/exciton_amplitudes.py" "${COMMON[@]}" --groups "$GROUPS_TO_PLOT"
python3 "$BASE/exciton_spectra.py"    "${COMMON[@]}" --groups "$GROUPS_TO_PLOT"
python3 "$BASE/decomposition.py"     "${COMMON[@]}"
python3 "$BASE/floquet_channels.py"   "${COMMON[@]}"
python3 "$BASE/fks_projection.py"      "${COMMON[@]}" --kpt "$KPT"

python3 "$BASE/plot_candidates.py" --data "$DATA" --img "$IMG"