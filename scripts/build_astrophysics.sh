#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 dragon2|hermes NATIVE_SOFTWARE_ROOT RESEARCH_PYTHON" >&2
    exit 2
fi
part=$1
base=$(realpath -m "$2")
research_python=$(realpath "$3")
mkdir -p "$base"
case "$part" in
dragon2)
    cd "$base/dragon2"
    test "$(git rev-parse HEAD)" = cd588707fe03c76f19bda1b8092e136dcbe3fe90
    bash start.sh > "$base/dragon-autotools.log" 2>&1
    ./configure --with-cfitsio=/usr --with-numcpu=2 \
        CC=gcc CXX=g++ F77=gfortran FFLAGS="-O2 -std=legacy -fallow-argument-mismatch" \
        > "$base/dragon-configure.log" 2>&1
    make -j 5 > "$base/dragon-build.log" 2>&1
    test -x ./DRAGON
    LD_LIBRARY_PATH="$PWD/.libs:$PWD/cparamlib/.libs" ldd ./.libs/DRAGON > "$base/dragon-ldd.log"
    ;;
hermes)
    source_dir="$base/hermes"
    test "$(git -C "$source_dir" rev-parse HEAD)" = 6ef9144308d189bf76c44ea5bf98e4f62be06c16
    test -d "$base/hermes_runtime/data"
    # The vendored GoogleTest 1.10 death-test source omits the fixed-width
    # integer header used by uintptr_t with current libstdc++.
    gtest_source="$source_dir/lib/gtest/googletest/src/gtest-death-test.cc"
    if ! grep -Fqx '#include <cstdint>' "$gtest_source"; then
        sed -i '1i#include <cstdint>' "$gtest_source"
    fi
    cmake -S "$source_dir" -B "$base/hermes_build" -G Ninja \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$base/hermes_installed" \
        -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
        -DPython3_EXECUTABLE="$research_python" -DENABLE_TESTING=ON -DENABLE_PYTHON=ON \
        -DDOWNLOAD_DATA=OFF -DHERMES_DATA_SOURCE_DIR="$base/hermes_runtime/data" \
        -DHERMES_ENABLE_FAST_MATH=OFF > "$base/hermes-configure.log" 2>&1
    cmake --build "$base/hermes_build" --parallel 5 > "$base/hermes-build.log" 2>&1
    HERMES_DATA_PATH="$base/hermes_runtime/data" OMP_NUM_THREADS=2 \
        ctest --test-dir "$base/hermes_build" --output-on-failure > "$base/hermes-ctest.log" 2>&1
    cmake --install "$base/hermes_build" > "$base/hermes-install.log" 2>&1
    ;;
*) echo "Unknown framework: $part" >&2; exit 2;;
esac
