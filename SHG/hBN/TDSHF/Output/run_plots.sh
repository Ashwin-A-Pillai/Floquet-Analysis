#!/usr/bin/env bash
set -euo pipefail
BASE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$BASE/plot_paths.sh"
set_output_root "${1:-}"
CALC="${2:-${calc:-${CALC:-FLQ_018}}}"
validate_calc "$CALC"
set_plot_data

COMPLEX_MODE="${COMPLEX_MODE:-Polar}"
VERBOSITY="${VERBOSITY:-${verbosity:-light}}"
COMPONENT="${COMPONENT:-y}"
GROUPS_TO_PLOT="${GROUPS_TO_PLOT:-G0001,G0002,G0004}"
KPT="${KPT:-1}"
PLOT_SCRIPTS="${PLOT_SCRIPTS:-resonance.py bands.py chi_complex.py polarization.py exciton_amplitudes.py exciton_spectra.py decomposition.py floquet_channels.py fks_projection.py plot_candidates_kappa.py}"

COMMON=(--data "$DATA" --output "$OUTPUT_ROOT/$CALC" --calc "$CALC"
        --component "$COMPONENT" --groups "$GROUPS_TO_PLOT" --kpt "$KPT"
        --cmode "$COMPLEX_MODE" --verb "$VERBOSITY" --plot-only)

for script in $PLOT_SCRIPTS; do
    if python3 "$BASE/$script" "${COMMON[@]}"; then
        continue
    else
        status=$?
        # Missing band/FKS snapshots are distinct from failed calculations.
        if (( status == 3 )) && [[ "$script" == bands.py || "$script" == fks_projection.py ]]; then
            echo "No saved $script snapshot for $CALC; continuing." >&2
        else
            exit "$status"
        fi
    fi
done
