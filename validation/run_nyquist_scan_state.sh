#!/usr/bin/env bash
# Validation-only harmonic-allocation stress: retain the warm susceptibility,
# but exercise changing nlim/Bessel shapes through the existing assignment code.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
build=$(cd "$1" && pwd)
cases=$(cd "$2" && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/alps-nyquist-b1-state.XXXXXXXX")
printf 'Nyquist B1 state-stress artifacts: %s\n' "$scratch"
read -r -a flags <<< "${FFLAGS:--O2 -g -fcheck=bounds -fbacktrace -ffpe-trap=overflow}"
read -r -a mpi_flags <<< "${MPIEXEC_FLAGS:---oversubscribe}"
fc=${MPIFC:-mpifort}; mpi=${MPIEXEC:-mpirun}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
awk '
 /^subroutine update_scan_wavevector/ {active=1}
 active && /^  use ALPS_var, only: proc0$/ {
 print "  use ALPS_var, only: proc0,iproc,nlim,nmax,sproc,bessel_array,kperp";next
 }
 /nmax\(is\)=1$/ {
 n++;print;print "         if(kperp>=.3d0) nmax(is)=3";print "         if(kperp>=.4d0) nmax(is)=5";next
 }
 {print}
 active && /if\(.not.proc0\) call determine_bessel_array/ {
 print "     if(.not.proc0) then"
 print "       if(lbound(bessel_array,1)/=nlim(1)-1.or.ubound(bessel_array,1)/=nlim(2)+1) &"
 print "           error stop \047B1 Bessel allocation bounds\047"
 print "       write(*,\047(a,1x,i0,1x,es25.16e3,5(1x,i0))\047) \047B1_STATE\047, &"
 print "           iproc,kperp,sproc,nlim(1),nlim(2),size(bessel_array),nmax(sproc)"
 print "     endif"
 }
 /^end subroutine update_scan_wavevector/ {active=0}
 END{if(n!=1)exit 3}
' "$repo/src/ALPS_fns.f90" > "$scratch/fns.f90"
(
 cd "$scratch"
 "$fc" "${flags[@]}" -I "$build" -c fns.f90
 objects=()
 for object in "$build"/*.o; do
  case $(basename "$object") in ALPS_fns.o|readers.o) continue;; esac
  objects+=("$object")
 done
 "$fc" "${flags[@]}" "${objects[@]}" fns.o -llapack -lblas -o ALPS
 sha256sum fns.f90 ALPS > provenance.txt
)
mkdir "$scratch/solution" "$scratch/distribution"
cp "$cases/mirror_perp.in" "$scratch/stress.in"
(cd "$scratch" && timeout 180 "$mpi" "${mpi_flags[@]}" -np 4 ./ALPS stress.in > stdout 2> stderr)
rg -q 'Finishing ALPS' "$scratch/stdout"
! rg -qi 'Fortran runtime error|SIGSEGV|SIGFPE|MPI_ABORT' "$scratch/stdout" "$scratch/stderr"
"$build/check_scan" check "$scratch/solution/stress.nyquist" 3
for spec in "$scratch/solution/stress.nyquist.scan:$scratch/stress.scientific" "$cases/solution/mirror_perp.nyquist.scan:$scratch/reference.scientific"; do
 awk '!/^#/ {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13,$14,$15,$19,$20,$21,$22,$23,$24,$25,$26}' \
  "${spec%:*}" > "${spec#*:}"
done
cmp "$scratch/stress.scientific" "$scratch/reference.scientific"
awk '/B1_STATE/ {if($8==3)a++;if($8==5)b++;if($7!=5*($6-$5+3))exit 1} END{if(a!=3 || b!=3)exit 1}' "$scratch/stdout"
printf '%s\n' 'PASS: changing harmonic assignments/Bessel shapes preserve warm scan science and accounting.'
