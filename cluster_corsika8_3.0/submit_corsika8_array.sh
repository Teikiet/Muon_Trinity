#!/bin/bash

set -euo pipefail

PARAMETERS=${1:?Usage: ./submit_corsika8_array.sh PARAMETERS.csv [OUTPUT_ROOT]}
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

if [[ ! -f "$PARAMETERS" ]]; then
    echo "ERROR: parameter file not found: $PARAMETERS" >&2
    exit 1
fi

rows=$(awk -F',' '
    NR > 1 && $0 !~ /^[[:space:]]*$/ && $0 !~ /^[[:space:]]*#/ { count++ }
    END { print count + 0 }
' "$PARAMETERS")

if (( rows == 0 )); then
    echo "ERROR: parameter file has no data rows: $PARAMETERS" >&2
    exit 1
fi

ZENITH=$(awk -F',' '
    NR == 1 { next }
    $0 !~ /^[[:space:]]*$/ && $0 !~ /^[[:space:]]*#/ {
        gsub(/\r/, "", $4)
        gsub(/^[[:space:]]+|[[:space:]]+$/, "", $4)
        print $4
        exit
    }
' "$PARAMETERS")

if [[ -z "$ZENITH" ]] || ! awk -v z="$ZENITH" 'BEGIN {
    exit !(z ~ /^[-+]?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/)
}'; then
    echo "ERROR: could not determine a valid zenith angle from $PARAMETERS" >&2
    exit 1
fi

ZENITH_NAME=$(awk -v z="$ZENITH" 'BEGIN {
    printf "%.15g", z + 0.0
}')

MIXED_ZENITH=$(awk -F',' -v expected="$ZENITH_NAME" '
    NR == 1 { next }
    $0 !~ /^[[:space:]]*$/ && $0 !~ /^[[:space:]]*#/ {
        gsub(/\r/, "", $4)
        gsub(/^[[:space:]]+|[[:space:]]+$/, "", $4)
        z = sprintf("%.15g", $4 + 0.0)
        if (z != expected) { print z; exit }
    }
' "$PARAMETERS")
if [[ -n "$MIXED_ZENITH" ]]; then
    echo "ERROR: parameters.csv mixes zenith angles; first=$ZENITH_NAME, found=$MIXED_ZENITH" >&2
    exit 1
fi

OUTPUT_ROOT=${2:-/scratch/general/vast/u1520754/corsika8_array_results_zen${ZENITH_NAME}}

mkdir -p "$OUTPUT_ROOT"
echo "Submitting $rows CORSIKA 8 array tasks"
sbatch --array="1-${rows}%${rows}" \
    "$SCRIPT_DIR/run_corsika8_array.slurm" \
    "$PARAMETERS" "$OUTPUT_ROOT"
