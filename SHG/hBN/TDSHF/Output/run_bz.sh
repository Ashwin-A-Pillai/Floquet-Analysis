#!/usr/bin/env bash
set -euo pipefail

BASE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
OUTPUT_ROOT="${1:-${OUTPUT_ROOT:-$BASE/Output}}"
if (( $# > 0 )); then shift; fi

COMMON=(--output-root "$OUTPUT_ROOT" --groups G0001,G0002,G0004
        --harmonic 2 --component y --plots signed local interband)
MASTER="${BZ_DATA:-$BASE/Data/bz_maps.npz}"

if [[ -f "$MASTER" ]]; then
    SELECTION=()
    if (( $# > 0 )); then SELECTION=(--calcs "$@"); fi
    python3 "$BASE/plot_bz.py" --data "$MASTER" "${COMMON[@]}" "${SELECTION[@]}"
else
    if [[ -n "${BZ_DATA:-}" ]]; then
        echo "BZ_DATA does not exist: $MASTER" >&2
        exit 1
    fi
    if (( $# == 0 )); then
        shopt -s nullglob
        for archive in "$BASE"/FLQ_*/Data/bz_maps.npz; do
            calc_dir="$(dirname -- "$(dirname -- "$archive")")"
            set -- "$@" "$(basename -- "$calc_dir")"
        done
    fi
    if (( $# == 0 )); then
        echo "No BZ data found in $BASE/Data or $BASE/FLQ_*/Data" >&2
        exit 1
    fi
    for calc in "$@"; do
        if [[ ! "$calc" =~ ^FLQ_[0-9]{3}$ ]]; then
            echo "Invalid calculation identifier: $calc" >&2
            exit 1
        fi
        archive="$BASE/$calc/Data/bz_maps.npz"
        if [[ ! -f "$archive" ]]; then
            echo "Missing published BZ archive: $archive" >&2
            exit 1
        fi
    done
    for calc in "$@"; do
        python3 "$BASE/plot_bz.py" --data "$BASE/$calc/Data/bz_maps.npz" \
            --calcs "$calc" "${COMMON[@]}"
    done
fi
