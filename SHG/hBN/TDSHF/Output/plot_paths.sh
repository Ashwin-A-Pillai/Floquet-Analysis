#!/usr/bin/env bash
# Shared locations for the three launchers.
set_output_root() {
    OUTPUT_ROOT="${1:-${OUTPUT_ROOT:-${HBN:+${HBN%/}/Output}}}"
    OUTPUT_ROOT="${OUTPUT_ROOT:-$BASE/Output}"
    export OUTPUT_ROOT
}

set_plot_data() {
    if [[ -z "${DATA:-}" ]]; then
        for dir in "$BASE/Data" "$BASE/FLQ_018/Data" "$OUTPUT_ROOT/FLQ_018/Data"; do
            if [[ -f "$dir/plot_data.npz" ]]; then DATA="$dir/plot_data.npz"; break; fi
            if [[ -f "$dir/chi2_complex_${COMPONENT:-y}.csv" ]]; then DATA="$dir"; break; fi
        done
    fi
    : "${DATA:?Set DATA to plot_data.npz or its directory}"
    export DATA
}

set_bz_data() {
    if [[ -z "${BZ_DATA:-}" ]]; then
        for archive in "$BASE/Data/bz_maps.npz" "$BASE/hBN_BZ_maps/Data/bz_maps.npz"; do
            if [[ -f "$archive" ]]; then BZ_DATA="$archive"; break; fi
        done
    fi
    if [[ -z "${BZ_DATA:-}" ]]; then
        for root in "$BASE" "$OUTPUT_ROOT"; do
            if compgen -G "$root/FLQ_*/Data/bz_maps.npz" >/dev/null; then BZ_DATA="$root"; break; fi
        done
    fi
    : "${BZ_DATA:?Set BZ_DATA to the master bz_maps.npz or root of the per-frequency archives}"
    if [[ -f "$BZ_DATA/bz_maps.npz" ]]; then BZ_DATA="$BZ_DATA/bz_maps.npz"; fi
    if [[ -f "$BZ_DATA/Data/bz_maps.npz" ]]; then BZ_DATA="$BZ_DATA/Data/bz_maps.npz"; fi
    export BZ_DATA
}

validate_calc() {
    [[ "$1" =~ ^FLQ_[0-9]{3}$ ]] || { echo "Invalid calculation: $1" >&2; return 2; }
}
