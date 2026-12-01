#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: $0 RESEARCH_CACHE PUBLIC_ARCHIVE" >&2
    exit 2
fi
cache=$(realpath "$1")
archive=$(realpath "$2")
repo=$(realpath "$(dirname "$0")/..")
cd "$repo"
previous="$cache/cycle3"
old="$cache/cycle2"
current="$cache/cycle4"
python="${RST_RESEARCH_PYTHON:-$cache/mamba/envs/neutrinos/bin/python}"
fermi="${RST_FERMI_ENV:-$cache/mamba/envs/fermi}"
micro="${RST_MICROMAMBA:-$cache/bin/micromamba}"
mkdir -p "$current/logs"
export PYTHONPATH="$repo/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
fpython() { "$micro" run -p "$fermi" python "$@"; }

allsky() {
    fpython scripts/lat_cycle4_allsky.py --raw "$old/raw" --source "$previous/lat262"         --out "$current/lhaaso_lat" --workers 3
    for region in inner outer; do
        longitude=70
        [[ "$region" == inner ]] || longitude=180
        "$python" scripts/lat_cycle4_matched.py catalog --xml "$archive/fermi/gll_psc_v32.xml"             --templates "$old/physical/extended" --shared "$old/physical"             --out "$current/lhaaso_catalog/$region" --centre "$longitude"
        fpython scripts/lat_cycle4_fold.py --observation "$current/lhaaso_lat/$region"             --catalog "$current/lhaaso_catalog/$region" --out "$current/fold_$region" --selection SOURCE \
        --catalog-batches 4 --workers 3 --groups catalog_point catalog_extended isotropic bipolar_basis
    done
}
selection_catalog() {
    local name=$1 input="$previous/results/selections/$1" obs="$current/selections/$1"
    local groups=(catalog_point catalog_extended isotropic bipolar_basis bright)
    if [[ "$name" == SOURCE ]]; then
        input="$previous/lat262"
        groups=(bright)
    fi
    mkdir -p "$obs"
    for key in counts.fits exposure.fits; do
        ln -snf "$input/$key" "$obs/$key"
    done
    ln -snf "$previous/lat262/livetime.fits" "$obs/livetime.fits"
    fpython scripts/lat_cycle4_fold.py --observation "$obs" --catalog "$old/physical"         --bright "$previous/bright_models" --out "$current/fold_$name" --selection "$name"         --catalog-batches 3 --workers 2 --groups "${groups[@]}"
}
render_bank() {
    export PYTHONPATH="$previous/hermes/installed/lib/python3.12/site-packages:$PYTHONPATH"
    export HERMES_DATA_PATH="$old/software/hermes_runtime/data"
    export HERMES_NUM_THREADS="${RST_HERMES_THREADS:-3}"
    for history in calibrated original released; do
        for nside in 512 1024; do
            "$python" scripts/hermes_cycle4_bank.py --cache "$cache" --out "$current/bank"                 --case "${history}_base" --nside "$nside" > "$current/logs/bank-${history}_base-$nside.log" 2>&1 &
            local a=$!
            "$python" scripts/hermes_cycle4_bank.py --cache "$cache" --out "$current/bank"                 --case "${history}_radial" --nside "$nside" > "$current/logs/bank-${history}_radial-$nside.log" 2>&1 &
            local b=$!
            wait "$a"
            wait "$b"
        done
    done
}

allsky > "$current/logs/repro-matched-data.log" 2>&1 &
allsky_pid=$!
render_bank &
emission_pid=$!
catalog_pids=()
for selection in SOURCE PSF0 PSF1 PSF2 PSF3 CLEAN; do
    selection_catalog "$selection" > "$current/logs/catalog-$selection.log" 2>&1 &
    catalog_pids+=($!)
done
for p in "${catalog_pids[@]}"; do wait "$p"; done
wait "$allsky_pid"
wait "$emission_pid"
fpython scripts/lat_cycle4_schedule.py --cache "$cache" --timeout 43200 --workers 4 \
        --observations SOURCE early late PSF0 PSF1 PSF2 PSF3 CLEAN inner outer     > "$current/logs/fold-bank.log" 2>&1
"$python" scripts/lat_cycle4_production.py --cache "$cache" --config configs/cycle4/production.json \
        --out "$current/results/production"
"$python" scripts/lat_cycle4_matched.py compare --cache "$cache"     --wcda "$archive/lhaaso/wcda-source" --km2a "$previous/lhaaso/km2a-source-v2.tar.gz"     --physical results/cycle3/calibrated_consistency/calibrated_consistency.json \
        --out "$current/results/matched"
