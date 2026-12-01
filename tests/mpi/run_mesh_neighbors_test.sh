#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_DIR=$(cd "$SCRIPT_DIR/../.." && pwd)
BUILD_DIR=$(mktemp -d "${TMPDIR:-/tmp}/physicell-mesh-neighbors.XXXXXX")
echo "Mesh test artifacts: $BUILD_DIR"

# Unused mesh output routines are discarded, keeping this test independent of
# the simulation executable, intracellular libraries, and MPI startup.
"${PHYSICELL_CPP:-mpic++}" -std=c++11 -O1 -g -fno-omit-frame-pointer \
    -fsanitize=address,undefined -fno-sanitize-recover=all \
    -ffunction-sections -fdata-sections \
    "$SCRIPT_DIR/mesh_neighbors.cpp" "$REPO_DIR/BioFVM/BioFVM_mesh.cpp" \
    "$REPO_DIR/BioFVM/BioFVM_vector.cpp" \
    -Wl,--gc-sections -o "$BUILD_DIR/mesh_neighbors"
ASAN_OPTIONS="detect_leaks=0${ASAN_OPTIONS:+:$ASAN_OPTIONS}" "$BUILD_DIR/mesh_neighbors"
