#!/usr/bin/env bash
set -euo pipefail

BASE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
CALC="${calc:-${CALC:-FLQ_018}}"
DATA="${DATA:-$BASE/Data}"
OUTPUT_ROOT="${1:-${OUTPUT_ROOT:-${HBN:+${HBN%/}/Output}}}"
OUTPUT_ROOT="${OUTPUT_ROOT:-$BASE/Output}"
COMPLEX_MODE="${COMPLEX_MODE:-Polar}"
VERBOSITY="${VERBOSITY:-${verbosity:-light}}"
COMPONENT="${COMPONENT:-y}"
GROUPS_TO_PLOT="${GROUPS_TO_PLOT-G0001,G0002,G0004}"
KPT="${KPT:-1}"
PLOT_SCRIPTS="${PLOT_SCRIPTS:-resonance.py bands.py chi_complex.py polarization.py exciton_amplitudes.py exciton_spectra.py decomposition.py floquet_channels.py fks_projection.py plot_candidates_kappa.py}"

COMMON=(--data "$DATA" --output "$OUTPUT_ROOT/$CALC" --calc "$CALC"
        --component "$COMPONENT" --groups "$GROUPS_TO_PLOT" --kpt "$KPT"
        --cmode "$COMPLEX_MODE" --verb "$VERBOSITY")

for script in $PLOT_SCRIPTS; do
    python3 "$BASE/$script" "${COMMON[@]}"
done
