#!/usr/bin/env bash
# Independent of the production ALPS build. All build products stay in a temporary directory.
set -euo pipefail
source_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/alps-nyquist.XXXXXXXX")
trap 'rm -rf -- "$build_dir"' EXIT
compiler=${FC:-gfortran}
common=(-std=f2008 -Wall -Wextra -Wno-compare-reals -J "$build_dir" -I "$build_dir")
sources=("$source_root/src/ALPS_nyquist.f90" "$source_root/validation/nyquist/test_nyquist.f90")
"$compiler" "${common[@]}" -O0 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow \
  "${sources[@]}" -o "$build_dir/debug"
"$compiler" "${common[@]}" -O3 "${sources[@]}" -o "$build_dir/optimized"
cd -- "$build_dir"
./debug > debug.log
./optimized > optimized.log
diff -u debug.log optimized.log
cat debug.log
printf '%s\n' 'Debug and optimized printed results are identical.'
