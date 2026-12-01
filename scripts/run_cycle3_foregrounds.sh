#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 CYCLE2_CACHE CYCLE3_CACHE RESEARCH_PYTHON" >&2
    exit 2
fi
old=$(realpath "$1")
new=$(realpath -m "$2")
py=$(realpath "$3")
repo=$(realpath "$(dirname "$0")/..")
export HERMES_DATA_PATH="$old/software/hermes_runtime/data"
export PYTHONPATH="$old/software/hermes_corrected/lib/python3.12/site-packages:$repo/src"
export OPENBLAS_NUM_THREADS=1
mkdir -p "$new/emission" "$new/logs"
energies=(1 1.7782794100 3.1622776602 5.6234132519 10 17.7827941004 31.6227766017
          56.2341325190 100 177.827941004 316.227766017 562.341325190 1000)

render() {
    local label=$1 input=$2 nside=$3 profile=$4
    shift 4
    "$py" "$repo/scripts/hermes_transport_maps.py" --density "$input" \
        --out "$new/emission/$label" --nside "$nside" --cache 48 48 24 --los-steps 360 \
        --co-profile "$profile" --energy "${energies[@]}" --channels "$@" \
        > "$new/logs/$label.log" 2>&1
}

render_pair() {
    local tag=$1 input=$2
    render "${tag}_constant" "$input" 64 runtime_default hadronic_hi hadronic_h2
    render "${tag}_radialco" "$input" 64 published_2023 hadronic_h2
}

for type in released original; do
    if [[ $type == released ]]; then
        base="$old/propagation_inputs/density_BASE.fits.gz"
        radial="$old/propagation_inputs/density_RADIAL.fits.gz"
    else
        base="$old/dragon_runs/trial_base/output/model.fits.gz"
        radial="$old/dragon_runs/trial_radial/output/model.fits.gz"
    fi
    render_pair "${type}_base" "$base" &
    a=$!
    render_pair "${type}_radial" "$radial" &
    b=$!
    status=0
    wait "$a" || status=1
    wait "$b" || status=1
    if [[ $status -ne 0 ]]; then exit "$status"; fi
done

base="$old/dragon_runs/trial_base/output/model.fits.gz"
radial="$old/dragon_runs/trial_radial/output/model.fits.gz"
for extent in 64 128; do
    render "molecular_nside$extent" "$base" "$extent" published_2023 hadronic_h2
done
render molecular_nside256_full "$base" 256 published_2023 hadronic_h2 &
a=$!
render molecular_radial128 "$radial" 128 published_2023 hadronic_h2 &
b=$!
status=0
wait "$a" || status=1
wait "$b" || status=1
exit "$status"
