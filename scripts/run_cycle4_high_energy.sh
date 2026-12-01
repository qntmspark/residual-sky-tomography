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
old="$cache/cycle2"
prior="$cache/cycle3"
new="$cache/cycle4"
python="${RST_RESEARCH_PYTHON:-$cache/mamba/envs/neutrinos/bin/python}"
track="$new/results/tracks"
export PYTHONPATH="$prior/hermes/installed/lib/python3.12/site-packages:$repo/src:${PYTHONPATH:-}"
export HERMES_NUM_THREADS="${RST_HERMES_THREADS:-3}"
export HERMES_DATA_PATH="$new/flavor_runtime"
export OPENBLAS_NUM_THREADS=1
energy=(1000 1780 3162 5623 10000 17783 31623 56234 100000 177828 316228 562341 1000000)
channels=(neutrino_hi neutrino_h2)

"$python" scripts/dr2_cycle4_flavor.py --runtime "$old/software/hermes_runtime/data" \
    --out "$HERMES_DATA_PATH" --record "$track/aa_frag_flavor.json"

field() {
    local destination=$1 density=$2 nside=$3
    shift 3
    "$python" scripts/hermes_transport_maps.py --density "$density" --out "$destination" \
        --energy "${energy[@]}" --nside "$nside" --cache 32 32 16 --los-steps 180 \
        --co-profile published_2023 "$@"
}

anchors=()
ensemble=()
for family in conventional radial; do
    folder="$new/emission_muon_$family"
    field "$folder" "$prior/propagation_refined/$family/output/model.fits.gz" 32 --channels "${channels[@]}"
    anchors+=(--hermes "$family" "$folder/neutrino_hi_energy_cube.fits" "$folder/neutrino_h2_energy_cube.fits")
done
for variant in soft_lower soft_central soft_upper; do
    for family in conventional radial; do
        case_name="${family}_${variant}"
        folder="$new/emission_high_ensemble/$case_name"
        field "$folder" "$new/nuclei_ensemble/$case_name/output/model.fits.gz" 16 --attenuate \
            --channels hadronic_hi hadronic_h2 "${channels[@]}"
        ensemble+=(--hermes "$case_name" "$folder/neutrino_hi_energy_cube.fits" "$folder/neutrino_h2_energy_cube.fits")
    done
done
for seed in 82034 31024; do
    "$python" scripts/dr2_cycle4_response.py --cache "$prior/public_tracks" --seed "$seed" \
        --out "$track/response_$seed" --draws 250000 "${anchors[@]}"
done
"$python" scripts/dr2_cycle4_response.py --cache "$prior/public_tracks" --seed 370519 \
    --out "$track/ensemble_response" --draws 140000 "${ensemble[@]}"

"$python" scripts/dr2_cycle4_scenarios.py --first "$track/response_82034/flavored_response.npz" \
    --second "$track/response_31024/flavored_response.npz" --ensemble "$track/ensemble_response/flavored_response.npz" \
    --prior results/cycle3/calibrated_consistency/calibrated_consistency.json --out "$track"
"$python" scripts/lat_cycle4_tev_ensemble.py --ensemble "$new/emission_high_ensemble" --prior "$prior/emission" \
    --wcda "$archive/lhaaso/wcda-source" --km2a "$prior/lhaaso/km2a-source-v2.tar.gz" --tables results/archival \
    --out "$new/results/tev_ensemble"
