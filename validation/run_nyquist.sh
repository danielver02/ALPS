#!/usr/bin/env bash
# A2a checkpoint before physical assertions. Builds/runs only in fresh external scratch space.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/alps-nyquist-a2.XXXXXXXX")
case "$scratch/" in "$repo/"*) echo 'Scratch must be outside the checkout' >&2; exit 2;; esac
printf 'Nyquist A2 artifacts: %s\n' "$scratch"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
read -r -a mpi_flags <<< "${MPIEXEC_FLAGS:---oversubscribe}"
mpi=${MPIEXEC:-mpirun}
bash "$repo/validation/nyquist/run_tests.sh" > "$scratch/a1.log"
bash "$repo/validation/build_nyquist.sh" "$scratch/build"
"${FC:-gfortran}" -O0 -g -fcheck=all "$repo/validation/make_nyquist_cases.f90" -o "$scratch/make_cases"
"${FC:-gfortran}" -O0 -g -fcheck=all "$repo/validation/check_nyquist_summary.f90" -o "$scratch/check"
mkdir -p "$scratch/cases/solution" "$scratch/cases/distribution"
cd "$scratch/cases"
../make_cases
run() {
    local name=$1 expected_exit=${2:-0} code
    set +e
    timeout 180 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS "$name.in" < /dev/null > "$name.stdout" 2> "$name.stderr"
    code=$?
    set -e
    [[ $code != 124 && $code != 137 ]]
    if [[ $expected_exit == 0 ]]; then [[ $code == 0 ]]; else [[ $code != 0 ]]; fi
    rg -q 'Finishing ALPS' "$name.stdout"
    ! rg -qi 'Fortran runtime error|out of bounds|SIGSEGV|SIGFPE' "$name.stdout" "$name.stderr"
}
# A2a: smoke result is used only to check integration, then check existing operations.
run unstable
../check solution/unstable.nyquist.summary smoke
[[ ! -e solution/unstable.roots ]]
for name in legacy_root legacy_stable legacy_map legacy_scan legacy_plane; do run "$name"; done
../check solution/legacy_root.roots root
../check solution/legacy_stable.roots stable_root
[[ -s solution/legacy_map.map && -s solution/legacy_scan.scan_kpara_1.root_1 && -s solution/legacy_plane.scan_kpara_kperp.root_1 ]]
# Option 5 is now implemented; its former reserved fixture lacks the required two scans.
set +e
timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS reserved_5.in > reserved_5.stdout 2> reserved_5.stderr
code=$?
set -e
[[ $code != 0 && $code != 124 ]]
rg -q 'ERROR: scan_option=5 requires n_scan=2' reserved_5.stdout
# Option 4 is now implemented; its former reserved fixture lacks required scan input.
set +e
timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS reserved_4.in > reserved_4.stdout 2> reserved_4.stderr
code=$?
set -e
[[ $code != 0 && $code != 124 ]]
rg -q 'ERROR: scan_option=4 requires n_scan >= 1' reserved_4.stdout
if [[ -n ${ALPS_REFERENCE_EXE:-} ]]; then
    mkdir -p ../reference/solution ../reference/distribution
    cp legacy*.in ../reference/
    for name in legacy_root legacy_stable legacy_map legacy_scan legacy_plane; do
        (cd ../reference && timeout 180 "$mpi" "${mpi_flags[@]}" -np 4 "$ALPS_REFERENCE_EXE" "$name.in" > "$name.stdout" 2> "$name.stderr")
    done
    for file in ../reference/solution/*; do cmp "$file" "solution/$(basename "$file")"; done
fi
printf '%s\n' 'A2a checkpoint passed; beginning physical validation.'
# A2b closed physical assertions.
for spec in unstable:2 stable:0 positive:1 negative:1 positive_excluded:0 negative_excluded:0 strict:2 expanded:2 threshold:0 reverse_k:2 reverse_k_positive:1 normalized:2 normalized_expanded:2 samples_on:2; do
    name=${spec%:*}
    [[ $name == unstable ]] || run "$name"
    ../check "solution/$name.nyquist.summary" closed "${spec#*:}"
done
[[ -s solution/samples_on.nyquist.samples && ! -e solution/unstable.nyquist.samples ]]
for spec in unstable_rectangle:2 stable_rectangle:0; do
    name=${spec%:*}
    cp "$repo/tests/data/nyquist/$name.in" "fixture_$name.in"
    run "fixture_$name"
    ../check "solution/fixture_$name.nyquist.summary" closed "${spec#*:}"
done
cp "$repo/tests/data/nyquist/unstable_horizontal.in" fixture_horizontal.in
run fixture_horizontal
../check solution/fixture_horizontal.nyquist.summary open
while read -r j baseline_phase; do
    run "horizontal_$j"
    ../check "solution/horizontal_$j.nyquist.summary" open "$baseline_phase"
done < "$repo/tests/data/nyquist/horizontal_reference.dat"
for j in 1 3 5; do
    run "closure_$j"
    ../check "solution/closure_$j.nyquist.summary" closed 2 "solution/horizontal_$j.nyquist.summary"
 done
# Large-frequency behavior is an investigation, not a pinned numerical count.
for name in horizontal_6 horizontal_7 closure_7; do
    set +e
    timeout 180 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS "$name.in" > "$name.stdout" 2> "$name.stderr"
    code=$?
    set -e
    [[ $code == 0 || $code == 1 ]]
    rg -q 'Finishing ALPS' "$name.stdout"
    rg -q '^status=[0456]$' "solution/$name.nyquist.summary"
done
run far_tail
../check solution/far_tail.nyquist.summary open
run budget 1
../check solution/budget.nyquist.summary failed 4
run invalid_controls 1
../check solution/invalid_controls.nyquist.summary failed 1
# Bounds fail before request loops using the standard communicator-wide abort convention.
set +e
timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS invalid_bounds.in > invalid_bounds.stdout 2> invalid_bounds.stderr
code=$?
set -e
[[ $code != 0 && $code != 124 ]]
rg -q 'nyq_gamma_min must be strictly positive' invalid_bounds.stdout
# Fault injection is confined to a copied adapter after the real collective disp call.
mkdir ../fault
awk '
 /^      value=disp\(z\)$/ {
   hits++;print
   print "      block"
   print "        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan"
   print "        value=cmplx(ieee_value(0.d0,ieee_quiet_nan),0.d0,nyq_dp)"
   print "      end block"
   next
 }
 {print}
 END {if(hits!=1)exit 3}
' "$repo/src/ALPS_nyquist_driver.f90" > ../fault/adapter.f90
(
    cd ../fault
    "${MPIFC:-mpifort}" -O0 -g -fcheck=all -I ../build -c adapter.f90
    objects=()
    for object in ../build/*.o; do
        [[ $(basename "$object") == ALPS_nyquist_driver.o ]] || objects+=("$object")
    done
    "${MPIFC:-mpifort}" "${objects[@]}" adapter.o -llapack -lblas -o ALPS
)
set +e
timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../fault/ALPS unstable.in > fault.stdout 2> fault.stderr
code=$?
set -e
[[ $code != 0 && $code != 124 ]]
../check solution/unstable.nyquist.summary failed 2
rg -q '^rank_calls_min_max=1 1$' solution/unstable.nyquist.summary
rg -q 'Finishing ALPS' fault.stdout
! rg -q 'MPI_ABORT' fault.stderr
# Keep the actual physical result rather than the intentionally corrupted observation.
run unstable
../check solution/unstable.nyquist.summary closed 2
mkdir ../no_output
cp unstable.in ../no_output/
set +e
(cd ../no_output && timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS unstable.in > stdout.log 2> stderr.log)
code=$?
set -e
[[ $code != 0 && $code != 124 ]]
rg -q 'cannot write Nyquist summary' ../no_output/stdout.log
rg -q 'Finishing ALPS' ../no_output/stdout.log
printf '%s\n' 'PASS: Nyquist A2 integration and physical regressions.'
