#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/../.." && pwd)
build=$(mktemp -d /tmp/alps-k-unit.XXXXXXXX)
trap 'rm -rf "$build"' EXIT
cd "$build"
for optimization in -O0 -O3; do
 gfortran "$optimization" -g -fcheck=all -ffpe-trap=invalid,zero,overflow \
   "$repo/src/ALPS_nyquist.f90" "$repo/validation/k_scaled/test_bounds.f90" -o test_bounds
 ./test_bounds
done
