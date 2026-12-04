#!/usr/bin/env bash
set -euo pipefail

BASE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
OUTPUT_ROOT="${OUTPUT_ROOT:-${HBN:+${HBN%/}/Output}}"
if (( $# )) && [[ "$1" != FLQ_* ]]; then
    OUTPUT_ROOT="$1"
    shift
fi
export OUTPUT_ROOT="${OUTPUT_ROOT:-$BASE/Output}"
export PLOT_SCRIPTS="${PLOT_SCRIPTS:-resonance.py chi_complex.py polarization.py exciton_amplitudes.py exciton_spectra.py decomposition.py floquet_channels.py plot_candidates_kappa.py}"

for calc in "${@:-FLQ_018}"; do
    export calc
    bash "$BASE/run_plots.sh" "$OUTPUT_ROOT"
done
