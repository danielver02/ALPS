#!/usr/bin/env bash
# B2: coordinate gate, authoritative B1 point execution, independent physical checks and MPI recovery.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/alps-nyquist-b2.XXXXXXXX")
printf 'Nyquist B2 artifacts: %s\n' "$scratch"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
read -r -a flags <<< "${FFLAGS:--O2 -g -fcheck=bounds -fbacktrace -ffpe-trap=overflow}"
read -r -a mpi_flags <<< "${MPIEXEC_FLAGS:---oversubscribe}"
fc=${MPIFC:-mpifort}; mpi=${MPIEXEC:-mpirun}
# This gate is deliberately completed before any option-5 contour evaluation.
bash "$repo/validation/run_nyquist_plane_coordinates.sh" > "$scratch/coordinates.log"
bash "$repo/validation/build_nyquist.sh" "$scratch/build"
(
 cd "$scratch/build"
 awk '/^program check_growth$/{exit}{print}' "$repo/validation/check_nyquist_growth.f90" > readers.f90
 awk '/^program check_scan$/{exit}{print}' "$repo/validation/check_nyquist_scan.f90" > scan_readers.f90
 gfortran "${flags[@]}" -c readers.f90 scan_readers.f90
 gfortran "${flags[@]}" ALPS_nyquist.o ALPS_nyquist_growth.o readers.o "$repo/validation/check_nyquist_scan.f90" -o check_scan
 gfortran "${flags[@]}" ALPS_nyquist.o ALPS_nyquist_growth.o readers.o scan_readers.o "$repo/validation/check_nyquist_plane.f90" -o check_plane
 gfortran "${flags[@]}" "$repo/validation/make_nyquist_plane_cases.f90" -o make_cases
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
 if [[ $expected == 0 ]]; then [[ $code == 0 ]]; else [[ $code != 0 ]]; fi
 [[ $(rg -c '^Finishing ALPS' "$name.stdout") == 1 ]]
 ! rg -qi 'Fortran runtime error|SIGSEGV|SIGFPE|MPI_ABORT' "$name.stdout" "$name.stderr"
}
for name in coordinates_linear coordinates_log coordinates_reverse_log coordinates_mixed coordinates_polar coordinates_polar_log coordinates_magnitude coordinates_skew magnitude_component; do
 # Geometry assertions are independent of frequency-domain inventory; no growth requested.
 run "$name"
 ../build/check_plane coordinates "solution/$name.nyquist" "$repo/tests/data/nyquist_plane/$name.coordinates"
done
for name in mirror_plane reverse_plane stable_plane; do
 run "$name"
 ../build/check_plane check "solution/$name.nyquist" 9
 [[ ! -e solution/$name.roots && ! -e solution/$name.nyquist.growth ]]
 ../build/check_scan emit "solution/$name.nyquist" "$name.in"
 for input in single_*.in; do run "${input%.in}"; done
 ../build/check_scan compare "solution/$name.nyquist" solution
 if [[ $name == mirror_plane ]]; then
  for index in 003 005 007; do
   sed -e 's/nyq_omega_min=-.05,nyq_omega_max=.05,nyq_gamma_max=.08/nyq_omega_min=-.2,nyq_omega_max=.2,nyq_gamma_max=.16/' \
    "single_$index.in" > "expanded_$index.in"
   run "expanded_$index"
  done
  ../build/check_plane coverage solution/mirror_plane.nyquist solution
 fi
 rm single_*.in
done
../build/check_plane mirror solution/mirror_plane.nyquist
../build/check_scan stable solution/stable_plane.nyquist
../build/check_plane match solution/mirror_plane.nyquist solution/reverse_plane.nyquist
../build/check_plane coordinates solution/mirror_plane.nyquist "$repo/tests/data/nyquist_plane/mirror_plane.coordinates"
../build/check_plane coordinates solution/reverse_plane.nyquist "$repo/tests/data/nyquist_plane/reverse_plane.coordinates"
../build/check_plane emit_lines solution/mirror_plane.nyquist mirror_plane.in
for input in row_*.in column_*.in; do
 name=${input%.in}; run "$name"
 ../build/check_scan check "solution/$name.nyquist" 3
 ../build/check_plane match solution/mirror_plane.nyquist "solution/$name.nyquist"
done
rg -q '^harmonic_rebuilds=2$' solution/mirror_plane.nyquist.summary
rg -q '^harmonic_rebuilds=8$' solution/reverse_plane.nyquist.summary
rg -q '^harmonic_rebuilds=0$' solution/row_001.nyquist.summary
# Preserve option-4 detailed/compact formats and science against an identified pre-B2 executable.
if [[ -n ${ALPS_REFERENCE_EXE:-} ]]; then
 mkdir -p ../reference/solution ../reference/distribution
 for name in row_001 column_001; do
  cp "$name.in" ../reference/
  (cd ../reference && timeout 180 "$mpi" "${mpi_flags[@]}" -np 4 "$ALPS_REFERENCE_EXE" "$name.in" > "$name.stdout" 2> "$name.stderr")
  cmp "solution/$name.nyquist.dat" "../reference/solution/$name.nyquist.dat"
  for spec in "solution/$name.nyquist.scan:../reference/new.scan" "../reference/solution/$name.nyquist.scan:../reference/old.scan"; do
   awk '/^#/ {print;next} {for(i=1;i<=NF;i++)if(i<16||i>18)printf "%s ",$i;print ""}' "${spec%:*}" > "${spec#*:}"
  done
  cmp ../reference/new.scan ../reference/old.scan
  rg -v '^[A-Za-z_]*seconds[A-Za-z_]*=' "solution/$name.nyquist.summary" > ../reference/new.summary
  rg -v '^[A-Za-z_]*seconds[A-Za-z_]*=' "../reference/solution/$name.nyquist.summary" > ../reference/old.summary
  cmp ../reference/new.summary ../reference/old.summary
 done
fi
# Rectangular grid, disabled growth, exhausted logical budget and retained failed-search brackets.
awk ' /ns=2/ && !changed {sub(/ns=2/,"ns=1");changed=1} {print}' mirror_plane.in | \
 sed 's/nyq_find_max_growth=T/nyq_find_max_growth=F/' > rectangular.in
run rectangular
../build/check_plane check solution/rectangular.nyquist 6
sed '/^&nyquist/a\ nyq_growth_max_iterations=1,' mirror_plane.in > failed_growth.in
run failed_growth 1
../build/check_plane check solution/failed_growth.nyquist 9
../build/check_scan failed_growth solution/failed_growth.nyquist
sed '/^&nyquist/a\ nyq_sampling%max_evaluations=10,' mirror_plane.in > budget.in
run budget 1
../build/check_plane check solution/budget.nyquist 9
# Fault injection after the collective disp, plus local observations of unchanged assignments.
mkdir ../fault
awk '
 /^module alps_nyquist_driver$/ {print;print "  use alps_var, only: iproc,sproc,nlim,nmax,bessel_array";next}
 /^      value=disp\(z\)$/ {
 n++;print;print "      if(scan_option==5.and.abs(kperp-.3d0)<1.d-12.and.abs(kpar-.05d0)<1.d-12) &"
 print "          value=cmplx(ieee_value(0.d0,ieee_quiet_nan),0.d0,nyq_dp)";next
 }
 {print}
 /      call update_scan_wavevector\(rebuild\)/ {
 updates++
 print "      block"
 print "        integer :: audit"
 print "        character(64) :: audit_name"
 print "        write(audit_name,\047(a,i0,a)\047) \047assignment_rank_\047,iproc,\047.dat\047"
 print "        open(newunit=audit,file=trim(audit_name),status=\047unknown\047,position=\047append\047)"
 print "        if(proc0) then"
 print "          write(audit,\047(2(es25.16e3,1x),2(i0,1x),l1)\047) kperp,kpar,nmax,rebuild"
 print "        else"
 print "          if(lbound(bessel_array,1)/=nlim(1)-1.or.ubound(bessel_array,1)/=nlim(2)+1) &"
 print "              error stop \047B2 Bessel bounds\047"
 print "          write(audit,\047(2(es25.16e3,1x),3(i0,1x),l1,2(1x,i0))\047) &"
 print "              kperp,kpar,sproc,nlim,rebuild,lbound(bessel_array,1),ubound(bessel_array,1)"
 print "        endif"
 print "        close(audit)"
 print "      end block"
 }
 END{if(n!=1 || updates!=1)exit 3}
' "$repo/src/ALPS_nyquist_driver.f90" > ../fault/driver.f90
(
 cd ../fault
 "$fc" "${flags[@]}" -I ../build -c driver.f90
 objects=()
 for object in ../build/*.o; do
  case $(basename "$object") in ALPS_nyquist_driver.o|readers.o|scan_readers.o) continue;; esac
  objects+=("$object")
 done
 "$fc" "${flags[@]}" "${objects[@]}" driver.o -llapack -lblas -o ALPS
 sha256sum driver.f90 ALPS > provenance.txt
)
cp mirror_plane.in fault.in
run fault 1 ../fault/ALPS
../build/check_plane failure solution/fault.nyquist solution/mirror_plane.nyquist
rg -q '^scan_status=1$' solution/fault.nyquist.summary
rg -q '^unresolved_initial_contours=1$' solution/fault.nyquist.summary
rg -q '^evaluated_points=9$' solution/fault.nyquist.summary
awk '{if($3!=1 || $4!=1)exit 1;if($5=="T")t++;n++}END{if(n!=9||t!=2)exit 1}' assignment_rank_0.dat
for rank in 1 2 3; do
 awk 'NR==FNR {if(!/^#/){kp[++n]=$1;ka[n]=$2};next}
 {i++;if($1!=kp[i]||$2!=ka[i])exit 1;if(i==1){s=$3;lo=$4;hi=$5}
 if($3!=s||$4!=lo||$5!=hi||$7!=lo-1||$8!=hi+1)exit 1;if($6=="T")t++}
 END{if(i!=9||t!=2)exit 1}' solution/fault.nyquist.dat "assignment_rank_$rank.dat"
done
# Global input failures are rejected before contour work; I/O failure finalizes collectively.
sed 's/n_scan=2/n_scan=1/' mirror_plane.in > wrong_count.in
sed 's/scan_type=4/scan_type=3/' mirror_plane.in > same_types.in
sed 's/scan_type=3/scan_type=0/' mirror_plane.in > unsupported_type.in
sed 's/ns=2/ns=0/' mirror_plane.in > invalid_ns.in
sed 's/nres=1/nres=0/' mirror_plane.in > invalid_nres.in
sed '/^&nyquist/a\ nyq_geometry="horizontal",' mirror_plane.in > horizontal.in
sed 's/swf= *[0-9.E+-]*/swf=NaN/' mirror_plane.in > nonfinite.in
sed 's/5.9999999999999998E-02/0/' mirror_plane.in > zero_parallel.in
for name in wrong_count same_types unsupported_type invalid_ns invalid_nres horizontal nonfinite zero_parallel; do
 set +e
 timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS "$name.in" > "$name.stdout" 2> "$name.stderr"
 code=$?
 set -e
 [[ $code != 0 && $code != 124 ]]
 rg -q 'ERROR:' "$name.stdout"
done
mkdir ../no_output
cp mirror_plane.in ../no_output/
set +e
(cd ../no_output && timeout 30 "$mpi" "${mpi_flags[@]}" -np 4 ../build/ALPS mirror_plane.in > stdout 2> stderr)
code=$?
set -e
[[ $code != 0 && $code != 124 ]]
rg -q 'cannot initialize Nyquist scan output files' ../no_output/stdout
rg -q 'Finishing ALPS' ../no_output/stdout
printf '%s\n' 'PASS: B2 plane coordinates, independent points/lines, reverse order, aligned outputs and MPI fault recovery.'
