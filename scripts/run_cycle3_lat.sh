#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
    echo "Usage: $0 RESEARCH_CACHE FERMICONDA RESEARCH_PYTHON MICROMAMBA" >&2
    exit 2
fi
bundle=$(realpath "$1")
fermi=$(realpath "$2")
py=$(realpath "$3")
mamba=$(realpath "$4")
repo=$(realpath "$(dirname "$0")/..")
old="$bundle/cycle2"
new="$bundle/cycle3"
export PYTHONPATH="$repo/src" OPENBLAS_NUM_THREADS=1
mkdir -p "$new/logs"
exec_fermi() {
    "$mamba" run -p "$fermi" python "$repo/scripts/$1.py" "${@:2}"
}

exec_fermi lat_cycle3_weekly --raw "$old/raw" --weekly "$old/weekly" --out "$new/lat262" \
    --first 10 --last 271 --workers 7 --wait-seconds 9000 > "$new/logs/lat262-prepare.log" 2>&1
exec_fermi fermi_cycle2_data --raw "$old/raw" --checkpoint "$old/weekly" --out "$new/lat158_late" \
    --first 114 --last 271 --workers 4 > "$new/logs/lat158-late-prepare.log" 2>&1

run_epoch() {
    local period=$1 batches=$2
    exec_fermi fermi_cycle2_fold --observation "$new/$period" --models "$old/physical" \
        --out "$new/fold_$period" --workers 3 --catalog-batches "$batches" --extended-batches 3
    "$py" "$repo/scripts/lat_cycle3_atlas.py" --observation "$new/$period" --folded "$new/fold_$period" \
        --out "$new/results/$period" --families base_min gamma_optimized_min \
        --source-mask-atlas "$new/results/lat104/base_min_full.fits"
}
run_epoch lat262 8 > "$new/logs/lat262-fold.log" 2>&1 &
joint=$!
run_epoch lat158_late 7 > "$new/logs/lat158-late-fold.log" 2>&1 &
late=$!
status=0
wait "$joint" || status=1
wait "$late" || status=1
exit "$status"
