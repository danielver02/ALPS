# Standalone Nyquist mathematical validation

From the repository root, with GNU Fortran on `PATH`:

```sh
bash validation/nyquist/run_tests.sh
```

The script builds and executes debug and optimized variants in a temporary directory,
checks that their printed results agree, and removes all build products. It does not
use the ALPS Makefile, initialize ALPS, or link MPI or numerical libraries.
`FC` may select another GNU-compatible compiler command. Tested with gfortran 11.4.0.

For a manual debug build (replace `/absolute/path/to/ALPS_git`):

```sh
mkdir -p /tmp/nyquist-build
cd /tmp/nyquist-build
gfortran -std=f2008 -O0 -g -Wall -Wextra -Wno-compare-reals \
  -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow \
  /absolute/path/to/ALPS_git/src/ALPS_nyquist.f90 \
  /absolute/path/to/ALPS_git/validation/nyquist/test_nyquist.f90 \
  -o test_nyquist
./test_nyquist
```

For the optimized run, replace the debug/runtime flags with `-O3`. Avoid
`-ffast-math`, which can invalidate IEEE finite-value checks. Exact floating-point
comparisons in the module deliberately detect coincident points and exhausted
coordinate resolution; `-Wno-compare-reals` suppresses those intentional warnings.
The tests inject quiet NaN and infinity, but all arithmetic on usable values must
survive invalid/divide-by-zero/overflow traps. Underflow is not trapped: values
that have already underflowed to exact zero are rejected.

Minimal calling pattern, inside a Fortran program using `ALPS_nyquist`:

```fortran
! evaluator is a subroutine matching nyq_evaluator; all declarations precede calls.
type(nyq_path) :: path
type(nyq_options) :: controls
type(nyq_result) :: answer
integer :: status
call nyq_rectangle(-1._nyq_dp,1._nyq_dp,0.25_nyq_dp,1.5_nyq_dp,path,status)
! Check status == nyq_ok before proceeding.
call nyq_evaluate(evaluator,path,controls,answer,save_samples=.true.)
! Use answer%winding only when answer%integer_accepted is true.
! For a horizontal path use answer%phase, without interpreting it as a root count.
call nyq_write_ascii('path.dat',answer,status)
```

Evaluator signature:

```fortran
subroutine evaluator(z, value, status)
  use ALPS_nyquist, only: nyq_dp
  complex(nyq_dp), intent(in) :: z
  complex(nyq_dp), intent(out) :: value
  integer, intent(out) :: status
  ! Compute reliable value; status=0 on success, any other integer on failure.
end subroutine
```

Samples are retained only with `save_samples=.true.`. ASCII writing is an explicit
separate operation that replaces the named output file. Its columns are
`Re(z) Im(z) Re(F) Im(F) cumulative_phase` in path order. The test driver verifies
this output and deletes its temporary `samples.dat`.

See `../../NYQUIST_A1_RESULTS.md` for mathematical expectations, measured results,
convergence limitations, status meanings, and the intended A2 adapter contract.
