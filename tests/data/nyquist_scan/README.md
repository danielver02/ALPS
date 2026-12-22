# Nyquist wavevector-line fixtures

These complete inputs use the existing warm nonrelativistic analytic proton/electron
backend and four MPI ranks. Build with `validation/build_nyquist.sh`, create
`solution/` and `distribution/` in an isolated run directory, then invoke
`mpirun --oversubscribe -np 4 /path/to/ALPS mirror_perp.in`.

- `reference.in`: A2/A3 reference at initial `(0.001,0.3)`, then kpar=0.31;
  linear growth spacing retains absolute tolerance and the original first bracket.
- `mirror_perp.in`: beta_parallel=10 for both species, proton anisotropy 2,
  isotropic electrons, zero drifts; kperp=0.2,0.3,0.4 at kpar=0.05.
  Two consecutive segments place the reference kperp=0.3 exactly at a boundary,
  which is evaluated once. Log growth spacing uses relative tolerance.
- `mirror_parallel.in`: the same mirror plasma, kpar=0.04,0.05,0.06 at kperp=0.3.
- `stable.in`: isotropic counterpart at kperp=0.2,0.3,0.4, kpar=0.05.

All use fixed user-defined frequency rectangles and explicit depth 32 as in A2/A3.
Accepted counts describe only those rectangles. The four numerical columns in
`.nyquist.dat` are kperp, kpar, original-box winding and the converged bracket
midpoint. Missing estimates/counts are NaN, not zero. Full diagnostics are in
`.nyquist.scan`; aggregate status and counters are in `.nyquist.summary`.

The Fortran fixture generator and the complete coordinate, independent-point,
compact/detailed consistency, legacy-output and failure gates are run by
`bash validation/run_nyquist_scan.sh`. Optional `ALPS_B1_REFERENCE_SOURCE` identifies
a pre-B1 source snapshot for the copied ordinary-scan coordinate observer and
option-3 compatibility comparison. Without it, the current ordinary scan is used.
No production root solver or determinant is changed by observation/fault variants.

The `*.coordinates` files preserve full-precision observations from the actual
pre-B1 ordinary scan, with root tracking bypassed only after coordinate generation.
They are checked even when a pre-B1 source snapshot is unavailable, independently
of the current shared coordinate helper. The preserved source SHA-256 values are:

- `ALPS_fns.f90`: `c73eba14bf3982831b41b861829add70e7a8857921feb4b9efc602cc53c2e728`.
- `ALPS_io.f90`: `2537c30b4d7cbe46909070f687ed4a77b3f2793de86f9ebce8240a8fd2a09eda`.
