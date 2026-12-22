#!/usr/bin/env bash
# Build an identified standalone ALPS executable without touching in-tree products.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
source_root=${ALPS_SOURCE_ROOT:-$repo}
build_dir=${1:-$(mktemp -d "${TMPDIR:-/tmp}/alps-nyquist-build.XXXXXXXX")}
mkdir -p "$build_dir"
build_dir=$(cd "$build_dir" && pwd)
case "$build_dir/" in "$repo/"*) echo 'Build directory must be outside the checkout' >&2; exit 2;; esac
cd "$build_dir"
read -r -a flags <<< "${FFLAGS:--O2 -g -fcheck=bounds -fbacktrace -ffpe-trap=overflow}"
read -r -a libs <<< "${ALPS_TEST_LIBS:--llapack -lblas}"
fc=${MPIFC:-mpifort}
"$fc" "${flags[@]}" -c "$source_root/distribution/distribution_analyt.f90"
for name in ALPS_rel_cache ALPS_var ALPS_io ALPS_analyt ALPS_com ALPS_NHDS ALPS_fns_rel ALPS_fns; do
    "$fc" "${flags[@]}" -c "$source_root/src/$name.f90"
done
if [[ -f $source_root/src/ALPS_nyquist_driver.f90 ]]; then
    "$fc" "${flags[@]}" -c "$source_root/src/ALPS_nyquist.f90"
    if [[ -f $source_root/src/ALPS_nyquist_growth.f90 ]]; then
        "$fc" "${flags[@]}" -c "$source_root/src/ALPS_nyquist_growth.f90"
    fi
    "$fc" "${flags[@]}" -c "$source_root/src/ALPS_nyquist_driver.f90"
fi
"$fc" "${flags[@]}" -c "$source_root/src/ALPS.f90"
"$fc" "${flags[@]}" ./*.o "${libs[@]}" -o ALPS
{
  "$fc" --version
  printf 'Flags: %s\n' "${flags[*]}"
  sha256sum "$source_root"/src/*.f90 "$source_root/distribution/distribution_analyt.f90" ALPS
} > provenance.txt
printf 'ALPS build: %s\n' "$build_dir"
