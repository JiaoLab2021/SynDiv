#!/bin/bash
set -euo pipefail

cmake ${CMAKE_ARGS:-} -S . -B conda_build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX"
cmake --build conda_build -j "$CPU_COUNT"
cmake --install conda_build
mkdir -p "$PREFIX/etc/conda/activate.d"
cp completion/conda_activate.sh "$PREFIX/etc/conda/activate.d/syndiv.sh"
