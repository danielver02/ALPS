# A2 warm bi-Maxwellian fixtures

Both species have beta_parallel=3 and zero drift, density=1; proton charge/mass
are 1, electron charge=-1 and mass=5.44617021487e-4. Proton anisotropy is 2 in
unstable cases and 1 in the stable control. Electrons are isotropic. The fixed
wavevector is (kperp,kpar)=(0.001,0.3), vA/c=1e-4. All species use the analytic,
nonrelativistic backend. Momentum grids are unused initialization placeholders.

`unstable_rectangle.in` and `stable_rectangle.in` select option 3 without guesses
or map/scan instructions. `unstable_horizontal.in` supplies a finite normalized
path at gamma=0.01, R=10; its phase is not an accepted instability count.
`unstable_roots.in` and `stable_roots.in` reproduce the ordinary reference roots.
The Fortran fixture generator in `validation/make_nyquist_cases.f90` produces
local inclusion/exclusion, convergence, negative-kpar, failure and closure cases.

`horizontal_reference.dat` contains measured finite-phase regression values,
columns log10(R) and phase in radians for R=1 through 1e5, gamma=0.01. These are
sampling-converged observations from the identified A2 build, not asymptotic
counts or analytically certified finite phases. The regression tolerance is
1e-8 radians. Independently sampled normalized rectangular bottoms reproduce
selected values; the remaining edges supply the non-negligible closure phase.
See `NYQUIST_A2_RESULTS.md` for provenance, bounds, analytic root references,
performance and unresolved large-frequency behavior.

Run from an isolated directory with `solution/` and `distribution/` present:

```sh
mpirun --oversubscribe -np 4 /path/to/ALPS /path/to/unstable_rectangle.in
```

The complete scratch-only test command is `bash validation/run_nyquist.sh` from
the repository root. No baseline regeneration is performed by that command.
