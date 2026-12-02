#!/usr/bin/env bash
set -euo pipefail

: "${RST_RESEARCH_CACHE:?set the absolute native research cache}"
: "${RST_ARCHIVE_CACHE:?set the absolute public archive cache}"
b=$(realpath "$RST_RESEARCH_CACHE")
f="$b/final"
mkdir -p "$f" "$f/co_bank"
export OPENBLAS_NUM_THREADS=1
export HERMES_NUM_THREADS="${HERMES_NUM_THREADS:-2}"
export PYTHONPATH="$PWD/src"
export HERMES_DATA_PATH="$b/cycle2/software/hermes_runtime/data"
py="$b/mamba/envs/neutrinos/bin/python"
fermi=("$b/bin/micromamba" run -p "$b/mamba/envs/fermi" python)
cases=(released_base released_radial original_base original_radial calibrated_base calibrated_radial)
case "${1:-}" in
    radiation)
        for name in "${cases[@]}"; do
            (
                export PYTHONPATH="$b/cycle3/hermes/installed/lib/python3.12/site-packages:$PYTHONPATH"
                for level in 512 1024; do
                    "$py" scripts/hermes_cycle4_bank.py --cache "$b" --out "$f/co_bank" \
                        --case "$name" --nside "$level" --channels hadronic_h2 --co-profile runtime_default
                done
            ) >"$f/co_$name.log" 2>&1 &
        done
        failed=0
        for process in $(jobs -p); do wait "$process" || failed=1; done
        exit "$failed"
        ;;
    folds)
        for sample in SOURCE early; do
            obs="$b/cycle4/selections/SOURCE"
            if [[ "$sample" == early ]]; then obs="$b/cycle2/lat104"; fi
            "${fermi[@]}" scripts/lat_cycle4_fold.py --observation "$obs" \
                --catalog "$b/cycle2/physical" --out "$f/fold_$sample" --selection SOURCE \
                --groups --diffuse "$b/cycle2/physical" \
                --diffuse-groups gamma_optimized_min_inverse_compton
        done
        "${fermi[@]}" scripts/lat_final_fold.py --cache "$b"
        ;;
    profiles)
        for sample in SOURCE early; do
            out="$f/profiles/$sample"
            "$py" scripts/lat_final_profile.py --cache "$b" --sample "$sample" --with-co \
                --archive "$out/response_bank.npz" --out "$out" &
        done
        failed=0
        for process in $(jobs -p); do wait "$process" || failed=1; done
        ((failed == 0))
        "$py" scripts/verify_final_profiles.py --profiles "$f/profiles" --out "$f/profile_verification.json"
        ;;
    figures)
        "$py" scripts/plot_final_figures.py --cache "$b" --profiles "$f/profiles" \
            --wcda "$RST_ARCHIVE_CACHE/lhaaso/wcda-source" --out "$f/figures" --only $(seq 1 11)
        ;;
    *)
        echo 'Use: bash scripts/run_final_research.sh {radiation|folds|profiles|figures}' >&2
        exit 2
        ;;
esac
