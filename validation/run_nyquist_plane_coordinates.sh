#!/usr/bin/env bash
# Independent coordinate-only checkpoint. No Nyquist contour is evaluated here.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/alps-nyquist-plane-coordinates.XXXXXXXX")
reference=${ALPS_B2_REFERENCE_SOURCE:-$repo}
printf 'Nyquist plane coordinate artifacts: %s\n' "$scratch"
read -r -a flags <<< "${FFLAGS:--O2 -g -fcheck=bounds -fbacktrace -ffpe-trap=overflow}"
read -r -a mpi_flags <<< "${MPIEXEC_FLAGS:---oversubscribe}"
fc=${MPIFC:-mpifort}; mpi=${MPIEXEC:-mpirun}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash "$repo/validation/build_nyquist.sh" "$scratch/build"
ALPS_SOURCE_ROOT="$reference" bash "$repo/validation/build_nyquist.sh" "$scratch/reference"
mkdir -p "$scratch/cases/solution" "$scratch/cases/distribution" "$scratch/observer" "$scratch/probe"
awk -f "$repo/validation/observe_nyquist_plane.awk" "$reference/src/ALPS_fns.f90" > "$scratch/observer/fns.f90"
awk '
 /^     call refine_guess !alps_fns$/ {n++;print "     ! coordinate observer: no root solving";next}
 /  if \(proc0\) call init_param !alps_io/ {print;print "  if(proc0) scan_option=2 ! observe plane after legacy or corrected B1 input";next}
 {print} END{if(n!=1)exit 3}
' "$reference/src/ALPS.f90" > "$scratch/observer/main.f90"
(
 cd "$scratch/observer"
 "$fc" "${flags[@]}" -I ../reference -c fns.f90 main.f90
 objects=()
 for object in ../reference/*.o; do
  case $(basename "$object") in ALPS.o|ALPS_fns.o) continue;; esac
  objects+=("$object")
 done
 "$fc" "${flags[@]}" "${objects[@]}" fns.o main.o -llapack -lblas -o ALPS
 sha256sum fns.f90 main.f90 ALPS > provenance.txt
)
(
 cd "$scratch/probe"
 gfortran "${flags[@]}" "$repo/validation/make_nyquist_plane_cases.f90" -o make_cases
 gfortran "${flags[@]}" "$repo/validation/check_nyquist_plane_coordinates.f90" -o check_coordinates
 "$fc" "${flags[@]}" -I ../build -c "$repo/validation/observe_nyquist_plane.f90"
 objects=()
 for object in ../build/*.o; do
  case $(basename "$object") in ALPS.o) continue;; esac
  objects+=("$object")
 done
 "$fc" "${flags[@]}" "${objects[@]}" observe_nyquist_plane.o -llapack -lblas -o observe_plane
 sha256sum "$repo/validation/observe_nyquist_plane.f90" observe_plane > provenance.txt
)
cd "$scratch/cases"
../probe/make_cases
for name in mirror_plane reverse_plane coordinates_linear coordinates_log coordinates_reverse_log coordinates_mixed coordinates_polar coordinates_polar_log coordinates_magnitude coordinates_skew magnitude_component; do
 sed -e 's/scan_option=5/scan_option=2/' -e 's/use_map=T,nroots=2/use_map=F,nroots=0/' "$name.in" > "legacy_$name.in"
 timeout 90 "$mpi" "${mpi_flags[@]}" -np 4 ../observer/ALPS "legacy_$name.in" > "$name.legacy" 2> "$name.legacy.stderr"
 timeout 90 "$mpi" "${mpi_flags[@]}" -np 4 ../probe/observe_plane "legacy_$name.in" > "$name.generated" 2> "$name.generated.stderr"
 ../probe/check_coordinates "$name.legacy" "$name.generated"
 sed 's/scan_option=2/scan_option=4/' "legacy_$name.in" > "corrected_$name.in"
 timeout 90 "$mpi" "${mpi_flags[@]}" -np 4 ../observer/ALPS "corrected_$name.in" > "$name.corrected" 2> "$name.corrected.stderr"
 timeout 90 "$mpi" "${mpi_flags[@]}" -np 4 ../probe/observe_plane "corrected_$name.in" > "$name.corrected_generated" 2> "$name.corrected_generated.stderr"
 ../probe/check_coordinates "$name.corrected" "$name.corrected_generated"
 ../probe/check_coordinates "$name.corrected" "$repo/tests/data/nyquist_plane/$name.coordinates"
done
printf '%s\n' 'PASS: independent pre-B2 plane-coordinate checkpoint; no determinant evaluations.'
