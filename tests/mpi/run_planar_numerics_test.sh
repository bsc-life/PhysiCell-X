#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_DIR=$(cd "$SCRIPT_DIR/../.." && pwd)
BUILD_DIR=$(mktemp -d "${TMPDIR:-/tmp}/physicell-planar-numerics.XXXXXX")
echo "Planar test artifacts: $BUILD_DIR"

"${PHYSICELL_CPP:-mpic++}" -std=c++11 -O1 -g -fopenmp -mavx2 -mfma \
    -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer \
    -ffunction-sections -fdata-sections \
    "$SCRIPT_DIR/planar_numerics.cpp" \
    "$REPO_DIR/BioFVM/BioFVM_microenvironment.cpp" \
    "$REPO_DIR/BioFVM/BioFVM_solvers.cpp" \
    "$REPO_DIR/BioFVM/BioFVM_mesh.cpp" "$REPO_DIR/BioFVM/BioFVM_vector.cpp" \
    "$REPO_DIR/BioFVM/BioFVM_MultiCellDS.cpp" "$REPO_DIR/BioFVM/BioFVM_matlab.cpp" \
    "$REPO_DIR/BioFVM/BioFVM_utilities.cpp" "$REPO_DIR/BioFVM/pugixml.cpp" \
    "$REPO_DIR/DistPhy/DistPhy_Utils.cpp" \
    -Wl,--gc-sections -o "$BUILD_DIR/planar_numerics"
export ASAN_OPTIONS="detect_leaks=0${ASAN_OPTIONS:+:$ASAN_OPTIONS}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
"$BUILD_DIR/planar_numerics" --serial
for ranks in 1 2 3; do
    "${MPIEXEC:-mpiexec}" -n "$ranks" "$BUILD_DIR/planar_numerics" --mpi "$BUILD_DIR/export-$ranks"
done
