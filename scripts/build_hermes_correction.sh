#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: $0 NATIVE_SOFTWARE_ROOT GRID_ORIGIN_PATCH" >&2
    exit 2
fi
root=$(realpath "$1")
patch=$(realpath "$2")
cd "$root/hermes"
if git apply --unidiff-zero --reverse --check "$patch" >/dev/null 2>&1; then
    :
elif git apply --unidiff-zero --check "$patch"; then
    git apply --unidiff-zero "$patch"
else
    echo "HERMES source is not in the expected pre- or post-patch state" >&2
    exit 1
fi
cmake --build "$root/hermes_build" --parallel 4 > "$root/hermes-patched-build.log" 2>&1
export HERMES_DATA_PATH="$root/hermes_runtime/data"
export OMP_NUM_THREADS=2
ctest --test-dir "$root/hermes_build" -R "testGridTools|testHEALPix|testFITS" \
    --output-on-failure > "$root/hermes-patched-ctest.log" 2>&1
# The upstream Dragon2D unit test stores a value from the displaced grid.
# Check Dragon3D as shipped, then use hermes_density_check.py --require-tolerance
# with the installed module to check Dragon2D against the physical FITS grid.
"$root/hermes_build/testCosmicRays" --gtest_filter=CosmicRays.Dragon3D \
    >> "$root/hermes-patched-ctest.log" 2>&1
cmake --install "$root/hermes_build" --prefix "$root/hermes_corrected" \
    > "$root/hermes-patched-install.log" 2>&1
