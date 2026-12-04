#!/usr/bin/env bash
set -euo pipefail
BASE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$BASE/plot_paths.sh"
set_output_root "${1:-}"
CALC="${2:-${calc:-${CALC:-FLQ_018}}}"
validate_calc "$CALC"
set_plot_data
set_bz_data

ARCHIVE="$BZ_DATA"
if [[ -d "$ARCHIVE" ]]; then ARCHIVE="$ARCHIVE/$CALC/Data/bz_maps.npz"; fi
[[ -f "$ARCHIVE" ]] || { echo "Missing BZ archive: $ARCHIVE" >&2; exit 1; }
GROUPS_TO_PLOT="${GROUPS_TO_PLOT:-G0001,G0002,G0004}"
COMPONENT="${COMPONENT:-y}"
VERBOSITY="${VERBOSITY:-${verbosity:-light}}"

python3 "$BASE/plot_bz.py" --data "$ARCHIVE" --output-root "$OUTPUT_ROOT" \
    --calcs "$CALC" --groups "$GROUPS_TO_PLOT" --harmonic 2 --component "$COMPONENT" \
    --plots signed local interband --formats png pdf

python3 "$BASE/interference.py" --data "$DATA" \
    --bz-data "$OUTPUT_ROOT/$CALC/Data/bz_maps.npz" --output-root "$OUTPUT_ROOT" \
    --calc "$CALC" --kind matrix --component "$COMPONENT" --groups "$GROUPS_TO_PLOT" \
    --pair "${INTERFERENCE_PAIR:-G0001,G0002}" --verb "$VERBOSITY"
