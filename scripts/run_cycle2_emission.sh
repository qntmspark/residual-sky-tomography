#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 3 || $# -gt 4 ]]; then
    echo "Usage: $0 CYCLE2_CACHE RESEARCH_PYTHON core|ensemble|convergence [WORKERS]" >&2
    exit 2
fi
export RST_EMISSION_CACHE
RST_EMISSION_CACHE=$(realpath "$1")
export RST_EMISSION_PYTHON
RST_EMISSION_PYTHON=$(realpath "$2")
export RST_EMISSION_SCRIPT
RST_EMISSION_SCRIPT=$(realpath "$(dirname "$0")/hermes_transport_maps.py")
software="$RST_EMISSION_CACHE/software"
py_site=$("$RST_EMISSION_PYTHON" -c 'import sys; print(f"python{sys.version_info.major}.{sys.version_info.minor}")')
export HERMES_DATA_PATH="$software/hermes_runtime/data"
export PYTHONPATH="$software/hermes_corrected/lib/$py_site/site-packages"
export OPENBLAS_NUM_THREADS=1

mkdir -p "$RST_EMISSION_CACHE/emission/logs"
run_case() {
    local density=$1 target=$2
    shift 2
    "$RST_EMISSION_PYTHON" "$RST_EMISSION_SCRIPT" \
        --density "$RST_EMISSION_CACHE/dragon_runs/$density/output/model.fits.gz" \
        --out "$RST_EMISSION_CACHE/emission/$target" "$@" \
        > "$RST_EMISSION_CACHE/emission/logs/${target//\//_}.log" 2>&1
}

case "$3" in
core)
    jobs=()
    for case in trial_base trial_radial; do
        run_case "$case" "$case" --nside 32 --cache 32 32 16 --los-steps 180 \
            --energy 1 1.7782794100 3.1622776602 5.6234132519 10 17.7827941004 \
            31.6227766017 56.2341325190 100 177.827941004 316.227766017 562.341325190 1000 \
            --channels hadronic_hi hadronic_h2 inverse_compton_cmb inverse_compton_isrf brems_hi brems_h2 &
        jobs+=("$!")
    done
    for case in base_public_input radial_published_parameters; do
        run_case "$case" "${case}_high" --nside 16 --cache 24 24 12 --los-steps 180 \
            --energy 1000 10000 30000 100000 300000 --attenuate \
            --channels hadronic_hi hadronic_h2 neutrino_hi neutrino_h2 &
        jobs+=("$!")
    done
    failure=0
    for process in "${jobs[@]}"; do wait "$process" || failure=1; done
    exit "$failure"
    ;;
ensemble)
    export -f run_case
    find "$RST_EMISSION_CACHE/dragon_runs" -mindepth 2 -maxdepth 2 -name completed.json -printf '%h\n' | \
        sed 's|.*/||' | sort | xargs -r -n1 -P "${4:-2}" bash -c '
            run_case "$1" "ensemble/$1" --nside 8 --cache 16 16 8 --los-steps 120 \
                --energy 10 100 1000 10000 100000 --channels hadronic_hi hadronic_h2 neutrino_hi neutrino_h2
        ' bash
    ;;
convergence)
    for nside in 32 64; do
        run_case trial_base "convergence_base_$nside" --nside "$nside" --cache 48 48 24 --los-steps 360 \
            --energy 10 100 --channels hadronic_hi hadronic_h2
    done
    ;;
*) echo "Unknown emission stage: $3" >&2; exit 2 ;;
esac
