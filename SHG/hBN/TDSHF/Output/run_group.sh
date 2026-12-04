#!/usr/bin/env bash
set -euo pipefail
BASE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$BASE/plot_paths.sh"
if (( $# )) && [[ "$1" != FLQ_* ]]; then set_output_root "$1"; shift
else set_output_root; fi
set_plot_data
set_bz_data

if (( $# == 0 )); then set -- FLQ_011 FLQ_014 FLQ_015 FLQ_016 FLQ_017 FLQ_018 FLQ_019; fi
for calc in "$@"; do
    validate_calc "$calc"
    export calc
    bash "$BASE/run_plots.sh" "$OUTPUT_ROOT"
    bash "$BASE/run_bz.sh" "$OUTPUT_ROOT"
done

python3 "$BASE/interference.py" --data "$DATA" --bz-data "$BZ_DATA" \
    --output-root "$OUTPUT_ROOT" --kind sweep --calcs "$@" --component "${COMPONENT:-y}" \
    --groups "${GROUPS_TO_PLOT:-G0001,G0002,G0004}" \
    --pair "${INTERFERENCE_PAIR:-G0001,G0002}" --verb "${VERBOSITY:-${verbosity:-light}}"
