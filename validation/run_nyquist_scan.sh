#!/usr/bin/env bash
# B1: coordinate checkpoint, MPI state/cache isolation, independent points, aligned outputs and recovery.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/alps-nyquist-b1.XXXXXXXX")
printf 'Nyquist B1 artifacts: %s\n' "$scratch"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
read -r -a flags <<< "${FFLAGS:--O2 -g -fcheck=bounds -fbacktrace -ffpe-trap=overflow}"
read -r -a mpi_flags <<< "${MPIEXEC_FLAGS:---oversubscribe}"
fc=${MPIFC:-mpifort}; mpi=${MPIEXEC:-mpirun}
bash "$repo/validation/build_nyquist.sh" "$scratch/build"
(
 cd "$scratch/build"
 awk '/^program check_growth$/{exit}{print}' "$repo/validation/check_nyquist_growth.f90" > readers.f90
 gfortran "${flags[@]}" -c readers.f90
 gfortran "${flags[@]}" ALPS_nyquist.o ALPS_nyquist_growth.o readers.o "$repo/validation/check_nyquist_scan.f90" -o check_scan
 gfortran "${flags[@]}" "$repo/validation/make_nyquist_scan_cases.f90" -o make_cases
)
mkdir -p "$scratch/cases/solution" "$scratch/cases/distribution"
cd "$scratch/cases"
../build/make_cases
run() {
 local name=$1 expected=${2:-0} exe=${3:-../build/ALPS} code
 set +e
 timeout 180 "$mpi" "${mpi_flags[@]}" -np 4 "$exe" "$name.in" < /dev/null > "$name.stdout" 2> "$name.stderr"
 code=$?
 set -e
 [[ $code != 124 && $code != 137 ]]
 if [[ $expected == 0 ]]; then [[ $code == 0 ]]; elif [[ $expected == 1 ]]; then [[ $code != 0 ]]; fi
 rg -q 'Finishing ALPS' "$name.stdout"
 ! rg -qi 'Fortran runtime error|SIGSEGV|SIGFPE' "$name.stdout" "$name.stderr"
}
# Observe ordinary om_scan coordinates before entering any root-tracking or rebuilding.
# ALPS_B1_REFERENCE_SOURCE can identify the actual pre-B1 source snapshot.
reference=${ALPS_B1_REFERENCE_SOURCE:-$repo}
ALPS_SOURCE_ROOT="$reference" bash "$repo/validation/build_nyquist.sh" "$scratch/reference_build"
mkdir ../coordinates
awk '
 /^     call refine_guess !alps_fns$/ {n++; print "     ! coordinate-only observer: no root solving";next}
 {print} END{if(n!=1)exit 3}
' "$reference/src/ALPS.f90" > ../coordinates/main.f90
awk '
 /     if \(scan\(ik\)%type_s.ne.4\) then/ {
 n++
 print "     if (proc0.and.it==1) write(*,\047(a,2(1x,i0),2(1x,es25.16e3))\047) \047B1_COORD\047,0,ik,kperp_last,kpar_last"
 print "     if (proc0.and.mod(it,scan(ik)%n_res)==0) &"
 print "         write(*,\047(a,2(1x,i0),2(1x,es25.16e3))\047) \047B1_COORD\047,it/scan(ik)%n_res,ik,kperp,kpar"
 print "     cycle ! validation only: coordinates from ordinary scan, no root tracking"
 }
 {print} END{if(n!=1)exit 3}
' "$reference/src/ALPS_fns.f90" > ../coordinates/fns.f90
(
 cd ../coordinates
 "$fc" "${flags[@]}" -I ../reference_build -c fns.f90 main.f90
 objects=()
 for object in ../reference_build/*.o; do
  case $(basename "$object") in ALPS.o|ALPS_fns.o) continue;; esac
  objects+=("$object")
 done
 "$fc" "${flags[@]}" "${objects[@]}" fns.o main.o -llapack -lblas -o ALPS
 sha256sum fns.f90 main.f90 ALPS > provenance.txt
)
for input in coordinates_*.in segments.in; do
 name=${input%.in}
 run "$name" 2
 expected=5; [[ $name != segments ]] || expected=7
 ../build/check_scan check "solution/$name.nyquist" "$expected"
 sed -e 's/scan_option=4/scan_option=1/' -e 's/use_map=T,nroots=2/use_map=F,nroots=0/' "$input" > "ordinary_$name.in"
 run "ordinary_$name" 0 ../coordinates/ALPS
 ../build/check_scan coordinates "solution/$name.nyquist" "ordinary_$name.stdout"
 ../build/check_scan coordinates "solution/$name.nyquist" "$repo/tests/data/nyquist_scan/$name.coordinates"
done
run magnitude_transition 2
../build/check_scan check solution/magnitude_transition.nyquist 5
# Pre-B1 magnitude-reader bookkeeping used the old endpoint for following segments.
# B1's branch corrects that bug without altering option 1/2 coordinates.
awk '!/^#/ {n++;if(n==5 && ($1<.49999 || $1>.50001))exit 1} END{if(n!=5)exit 1}' solution/magnitude_transition.nyquist.dat
printf '%s\n' 'B1 coordinate checkpoint passed; beginning physical equivalence assertions.'
for spec in reference:2 mirror_perp:3 mirror_parallel:3 stable:3; do
 name=${spec%:*}
 run "$name"
 ../build/check_scan check "solution/$name.nyquist" "${spec#*:}"
 [[ ! -e solution/$name.roots && ! -e solution/$name.nyquist.growth ]]
 ../build/check_scan emit "solution/$name.nyquist" "$name.in"
 for input in single_*.in; do run "${input%.in}"; done
 ../build/check_scan compare "solution/$name.nyquist" solution
 if [[ $name == reference ]]; then
  # Identical names and input: compare scientific option-3 outputs with pre-B1.
  sed '/^&nyquist/a\ nyq_save_samples=T,' single_001.in > compat_samples.in
  run compat_samples
  mkdir -p ../compat/solution ../compat/distribution
  cp compat_samples.in ../compat/
  (cd ../compat && timeout 180 "$mpi" "${mpi_flags[@]}" -np 4 ../reference_build/ALPS compat_samples.in > stdout 2> stderr)
  for suffix in growth samples; do cmp "solution/compat_samples.nyquist.$suffix" "../compat/solution/compat_samples.nyquist.$suffix"; done
  # C1 adds explicit response/relativity labels; retain every pre-existing scientific field.
  rg -v '^[A-Za-z_]*seconds[A-Za-z_]*=|^species_[0-9]+_(response|relativistic)=' \
    solution/compat_samples.nyquist.summary > ../compat/new.summary
  rg -v '^[A-Za-z_]*seconds[A-Za-z_]*=|^species_[0-9]+_(response|relativistic)=' \
    ../compat/solution/compat_samples.nyquist.summary > ../compat/old.summary
  cmp ../compat/new.summary ../compat/old.summary
 fi
 rm single_*.in
 done
../build/check_scan mirror solution/mirror_perp.nyquist
../build/check_scan reference solution/reference.nyquist
../build/check_scan mirror solution/mirror_parallel.nyquist
../build/check_scan stable solution/stable.nyquist
# Expanded real-frequency bounds independently test adequacy of the mirror box.
sed 's/nyq_omega_min=-.05,nyq_omega_max=.05/nyq_omega_min=-.2,nyq_omega_max=.2/' mirror_perp.in > mirror_expanded.in
run mirror_expanded
../build/check_scan check solution/mirror_expanded.nyquist 3
../build/check_scan domain solution/mirror_perp.nyquist solution/mirror_expanded.nyquist
rg -q '^harmonic_rebuilds=2$' solution/mirror_perp.nyquist.summary
rg -q '^harmonic_rebuilds=0$' solution/mirror_parallel.nyquist.summary
# Optional storage uses distinct point files and never emits per-point growth histories.
sed '/^&nyquist/a\ nyq_save_samples=T,' stable.in > scan_samples.in
run scan_samples
../build/check_scan stable solution/scan_samples.nyquist
for index in 000001 000002 000003; do [[ -s solution/scan_samples.nyquist.point_$index.samples ]]; done
[[ ! -e solution/scan_samples.nyquist.growth ]]
# Retained positive original counts and brackets, never an unconverged midpoint.
sed '/^&nyquist/a\ nyq_growth_max_iterations=1,' mirror_perp.in > failed_growth.in
run failed_growth 1
../build/check_scan failed_growth solution/failed_growth.nyquist
sed '/^&nyquist/a\ nyq_sampling%max_evaluations=10,' mirror_perp.in > budget.in
run budget 1
../build/check_scan check solution/budget.nyquist 3
# Copied adapter injection at the interior wavevector; actual disp remains collective.
mkdir ../fault
awk '/^      value=disp\(z\)$/ {n++;print;print "      if(scan_option==4.and.abs(kperp-.3d0)<1.d-12) &";print "          value=cmplx(ieee_value(0.d0,ieee_quiet_nan),0.d0,nyq_dp)";next}{print}END{if(n!=1)exit 3}' \
 "$repo/src/ALPS_nyquist_driver.f90" > ../fault/driver.f90
(
 cd ../fault
 "$fc" "${flags[@]}" -I ../build -c driver.f90
 objects=()
 for object in ../build/*.o; do
  case $(basename "$object") in ALPS_nyquist_driver.o|readers.o) continue;; esac
  objects+=("$object")
 done
 "$fc" "${flags[@]}" "${objects[@]}" driver.o -llapack -lblas -o ALPS
 sha256sum driver.f90 ALPS > provenance.txt
)
cp mirror_perp.in fault.in
run fault 1 ../fault/ALPS
../build/check_scan failure solution/fault.nyquist
rg -q '^unresolved_initial_contours=1$' solution/fault.nyquist.summary
rg -q '^evaluated_points=3$' solution/fault.nyquist.summary
bash "$repo/validation/run_nyquist_scan_state.sh" "$scratch/build" "$scratch/cases"
# Invalid paths abort before determinant work; output errors finalize collectively.
sed 's/,ns=1,/,ns=0,/' mirror_perp.in > invalid_ns.in
sed 's/nres=3/nres=0/' mirror_perp.in > invalid_nres.in
sed 's/scan_type=3/scan_type=9/' mirror_perp.in > invalid_type.in
sed 's/swf= *[0-9.E+-]*/swf=0/' mirror_parallel.in > invalid_wavevector.in
sed 's/n_scan=2/n_scan=0/' mirror_perp.in > missing_scan.in
sed 's/n_scan=1/n_scan=2/' reference.in > missing_group.in
sed 's/swf= *[0-9.E+-]*/swf=NaN/' mirror_parallel.in > nonfinite_wavevector.in
sed '/^&nyquist/a\ nyq_geometry="horizontal",' mirror_perp.in > horizontal_scan.in
for name in invalid_ns invalid_nres invalid_type invalid_wavevector missing_scan missing_group nonfinite_wavevector horizontal_scan; do
 set +e
 timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS "$name.in" > "$name.stdout" 2> "$name.stderr"
 code=$?
 set -e
 [[ $code != 0 && $code != 124 ]]
 rg -q 'ERROR:|required input namelist not found' "$name.stdout"
done
mkdir ../no_output
cp mirror_perp.in ../no_output/
set +e
(cd ../no_output && timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS mirror_perp.in > stdout 2> stderr)
code=$?
set -e
[[ $code != 0 && $code != 124 ]]
rg -q 'cannot initialize Nyquist scan output files' ../no_output/stdout
rg -q 'Finishing ALPS' ../no_output/stdout
printf '%s\n' 'PASS: B1 coordinates, independent points, compact/detailed outputs, cache isolation and collective recovery.'
