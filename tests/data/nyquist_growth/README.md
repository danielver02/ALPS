# Stage A3 growth-search fixtures

These use the validated A2 warm analytic equilibrium at (kperp,kpar)=(0.001,0.3),
vA/c=1e-4, beta_parallel=3 for both species, isotropic electrons and zero drifts.
The unstable proton anisotropy is 2; the stable control changes it to 1.

- `unstable.in`: real bounds [-1,1], imaginary bounds [0.01,0.2], tolerance 1e-4;
  initial winding 2, final bracket contains growth near 0.085986.
- `stable.in`: valid initial zero winding, no bisection or growth estimate.
- `default_lower.in`: omits gamma_min to exercise the new 1e-4 default.
- `strip_budget.in`: initial count succeeds; the per-contour logical budget 650
  fails later on a strip. The last valid bracket is retained.
- `near_root.in`: depth 8 and tolerance 1e-14 deliberately leave a near-root strip
  unresolved. This is a failure fixture, not a successful tight growth estimate.

The growth flag is explicit; all other A2 inputs retain ordinary single-contour
behavior. These files do not replace the ordinary A2 fixtures or root outputs.
Run in an isolated directory with `solution/` present using four MPI ranks.
The test generator `validation/make_nyquist_growth_cases.f90` also supplies
normalized, iteration-limit, invalid-input and diagnostics cases. The complete
new test command is `bash validation/run_nyquist_growth.sh`; the unchanged A1/A2
regression entry point remains `bash validation/run_nyquist.sh`.
