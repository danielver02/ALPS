#!/usr/bin/env bash
# Stage A3 physics, exact-cache, strip equivalence, baseline and collective failure tests.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/alps-nyquist-a3.XXXXXXXX")
case "$scratch/" in "$repo/"*) exit 2;; esac
printf 'Nyquist A3 artifacts: %s\n' "$scratch"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
read -r -a mpi_flags <<< "${MPIEXEC_FLAGS:---oversubscribe}"
read -r -a flags <<< "${FFLAGS:--O2 -g -fcheck=bounds -fbacktrace -ffpe-trap=overflow}"
read -r -a libs <<< "${ALPS_TEST_LIBS:--llapack -lblas}"
mpi=${MPIEXEC:-mpirun}; fc=${MPIFC:-mpifort}
bash "$repo/validation/build_nyquist.sh" "$scratch/build"
(
  cd "$scratch/build"
  "${FC:-gfortran}" "${flags[@]}" -I . ALPS_nyquist.o ALPS_nyquist_growth.o \
    "$repo/validation/test_nyquist_growth.f90" -o test_growth
  ./test_growth > "$scratch/math.log"
  "${FC:-gfortran}" "${flags[@]}" -I . ALPS_nyquist.o ALPS_nyquist_growth.o \
    "$repo/validation/check_nyquist_growth.f90" -o check_growth
  "${FC:-gfortran}" "${flags[@]}" "$repo/validation/make_nyquist_growth_cases.f90" -o make_cases
)
mkdir -p "$scratch/cases/solution" "$scratch/cases/distribution"
cd "$scratch/cases"
../build/make_cases "$repo"
run() {
  local name=$1 expected=${2:-0} executable=${3:-../build/ALPS} code
  set +e
  timeout 180 "$mpi" "${mpi_flags[@]}" -np 4 "$executable" "$name.in" < /dev/null > "$name.stdout" 2> "$name.stderr"
  code=$?
  set -e
  [[ $code != 124 && $code != 137 ]]
  if [[ $expected == 0 ]]; then [[ $code == 0 ]]; else [[ $code != 0 ]]; fi
  rg -q 'Finishing ALPS' "$name.stdout"
  ! rg -qi 'Fortran runtime error|out of bounds|SIGSEGV|SIGFPE|MPI_ABORT' "$name.stdout" "$name.stderr"
}
for spec in growth:0 stable:1 threshold:1 default_lower:0 normalized:0 samples:0 initial_only:0 iteration_limit:4 budget:2 strip_budget:3 near_root:3; do
  name=${spec%:*}; expected=${spec#*:}; exit_code=0
  [[ $expected -le 1 ]] || exit_code=1
  run "$name" "$exit_code"
  ../build/check_growth validate "solution/$name.nyquist" "$expected"
done
[[ ! -e solution/growth.nyquist.samples && -s solution/samples.nyquist.samples ]]
rg -q '^growth_failure_A1_status=4$' solution/strip_budget.nyquist.summary
rg -q '^growth_failure_A1_status=5$' solution/near_root.nyquist.summary
# Independent, uncached ordinary contours with exactly the recorded strip bounds.
for source in growth normalized; do
  option=''
  [[ $source != normalized ]] || option=normalized
  ../build/check_growth strips "solution/$source.nyquist" "$source.in" "${source}_strip_" "$option"
  for input in "${source}_strip_"*.in; do run "${input%.in}"; done
  ../build/check_growth verify_strips "solution/$source.nyquist" "solution/${source}_strip_"
done
# Invalid user controls terminate through the established all-rank input-error path.
for name in invalid_tolerance negative_tolerance nan_tolerance invalid_iterations horizontal missing_upper; do
  set +e
  timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS "$name.in" < /dev/null > "$name.stdout" 2> "$name.stderr"
  code=$?
  set -e
  [[ $code != 0 && $code != 124 ]]
  rg -q 'ERROR:' "$name.stdout"
  [[ ! -e solution/$name.nyquist.summary ]]
done
# Omission must not silently supply a real-frequency bound of zero.
sed 's/nyq_omega_min=-1,//' growth.in > missing_real_bound.in
set +e
timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS missing_real_bound.in < /dev/null > missing_real_bound.stdout 2> missing_real_bound.stderr
code=$?
set -e
[[ $code != 0 && $code != 124 ]]
rg -q 'bounds must be finite and correctly ordered' missing_real_bound.stdout
# Build narrowly patched validation variants against the same identified objects.
for variant in uncached full fault; do
  mkdir "../$variant"
  if [[ $variant == fault ]]; then
    awk '
      /^      value=disp\(z\)$/ {
        n++;print
        print "      if (nyq_find_max_growth.and.logical_requests>630) then"
        print "        value=cmplx(ieee_value(0.d0,ieee_quiet_nan),0.d0,nyq_dp)"
        print "      endif"
        next
      }
      {print}
      END {if(n!=1)exit 3}
    ' "$repo/src/ALPS_nyquist_driver.f90" > "../$variant/adapter.f90"
  else
    awk '{if($0=="    cache_active=nyq_find_max_growth"){n++;print "    cache_active=.false."}else print}END{if(n!=1)exit 3}' \
      "$repo/src/ALPS_nyquist_driver.f90" > "../$variant/adapter.f90"
  fi
  if [[ $variant == full ]]; then
    awk '{if($0=="      strip_upper=answer%upper"){n++;print "      strip_upper=gmax"}else print}END{if(n!=1)exit 3}' \
      "$repo/src/ALPS_nyquist_growth.f90" > ../full/growth.f90
  fi
  (
    cd "../$variant"
    if [[ -f growth.f90 ]]; then "$fc" "${flags[@]}" -I ../build -c growth.f90; fi
    "$fc" "${flags[@]}" -I ../build -c adapter.f90
    objects=()
    for object in ../build/*.o; do
      [[ $(basename "$object") != ALPS_nyquist_driver.o ]] || continue
      if [[ -f growth.f90 && $(basename "$object") == ALPS_nyquist_growth.o ]]; then continue; fi
      objects+=("$object")
    done
    "$fc" "${flags[@]}" "${objects[@]}" ./*.o "${libs[@]}" -o ALPS
    sha256sum ./*.f90 ALPS > provenance.txt
  )
done
for name in uncached full; do
  cp growth.in "$name.in"
  run "$name" 0 "../$name/ALPS"
  ../build/check_growth compare solution/growth.nyquist "solution/$name.nyquist"
done
../build/check_growth validate solution/uncached.nyquist 0
cp growth.in fault.in
run fault 1 ../fault/ALPS
../build/check_growth validate solution/fault.nyquist 3
../build/check_growth cross_strip_hit solution/fault.nyquist solution/initial_only.nyquist
rg -q '^growth_failure_A1_status=2$' solution/fault.nyquist.summary
# Fault happened after a valid initial count and preserved its initial bracket.
rg -q '^growth_iterations=0$' solution/fault.nyquist.summary
cat "$scratch/math.log"
printf '%s\n' 'PASS: Nyquist A3 growth, cache, strip equivalence and failure tests.'
