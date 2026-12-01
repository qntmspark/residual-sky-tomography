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
root="$new/hermes"
src="$root/source"
data="$old/software/hermes_runtime/data"
pin=6ef9144308d189bf76c44ea5bf98e4f62be06c16
mkdir -p "$root"
if [[ ! -d "$src" ]]; then
    git -C "$old/software/hermes" worktree add --detach "$src" "$pin"
fi
test "$(git -C "$src" rev-parse HEAD)" = "$pin"
for patch in hermes_dragon2d_grid_origin hermes_dragon2d_radial_bound hermes_dragon2d_validated_anchor; do
    file="$repo/configs/propagation/$patch.patch"
    if ! git -C "$src" apply --unidiff-zero --reverse --check "$file" 2>/dev/null; then
        git -C "$src" apply --unidiff-zero "$file"
    fi
done
gtest="$src/lib/gtest/googletest/src/gtest-death-test.cc"
if ! grep -Fqx '#include <cstdint>' "$gtest"; then
    sed -i '1i#include <cstdint>' "$gtest"
fi
export HERMES_DATA_PATH="$data" OMP_NUM_THREADS=2
cmake -G Ninja -S "$src" -B "$root/build" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$root/installed" \
    -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
    -DPython3_EXECUTABLE="$py" -DENABLE_TESTING=ON -DENABLE_PYTHON=ON \
    -DENABLE_GIT=OFF -DGIT_SHA1=GITDIR-NOTFOUND \
    -DDOWNLOAD_DATA=OFF -DHERMES_DATA_SOURCE_DIR="$data" -DHERMES_ENABLE_FAST_MATH=OFF \
    > "$root/configure.log" 2>&1
cmake --build "$root/build" --parallel 4 > "$root/build.log" 2>&1
ctest --test-dir "$root/build" --output-on-failure --parallel 3 > "$root/ctest.log" 2>&1
cmake --install "$root/build" > "$root/install.log" 2>&1
python_lib=$("$py" -c 'import sys; print(f"python{sys.version_info.major}.{sys.version_info.minor}")')
export PYTHONPATH="$root/installed/lib/$python_lib/site-packages"
"$py" "$repo/scripts/hermes_grid_reproducer.py" --fixtures "$root/fixtures" \
    --out "$root/manufactured_grid.json" --build-label cycle3_domain_and_origin \
    --require-spatial-tolerance --require-domain > "$root/manufactured_grid.log" 2>&1
