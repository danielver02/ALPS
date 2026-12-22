# Wavevector-dependent Nyquist window validation

Development branch: `dev/nyquist-k-scaled`, isolated worktree
`/tmp/alps-k-scaled`, based on `8a489dd7`. The original checkout, staged
progress-output change, and production campaign configurations were preserved.
No production campaign was launched, restarted, or modified.

The implementation preserves `fixed` as the default. The proposed scaled
coefficients are **not suitable as general bounds for restarting the full
electron anisotropy survey**: the validation finds whistler modes outside
the proposed domain. Use the existing fixed `[-2,2]` real window for a restart
pending review. The conclusions apply only above the unchanged imaginary
lower bound and inside the unchanged upper bound.

## Implementation and bound consumers

The initial source audit found every use of `nyq_omega_min/max` in
`src/ALPS_nyquist_driver.f90`: input/contour construction, `run_nyquist` and
its growth call and summary, scan headers, `run_fastest_mode` (map bounds,
acceptance and domain output), and `run_all_unstable_modes` (search domain).
`ALPS_nyquist.f90` and `ALPS_nyquist_growth.f90` receive explicit domains;
they do not read the namelist. Their adaptive sampling, winding counts and
closed-strip bisection already propagate their input bounds.

The new pure `nyq_frequency_bounds` centralizes validation and
`min(cap,max(floor,C1*K,C2*K*K))`, with the total native `k*d_ref`.
Multiplication is capped before overflow. The driver constructs each contour
from effective bounds at entry to that wavevector calculation, freezes them
through growth searches, and stores them in the point result. Recovery uses
the selected point's saved bounds, even if the scan finished at a different
wavevector. Rank zero owns the contour; recovery domains are broadcast using
the existing collectives. The input fixed bounds are never overwritten.

Imaginary bounds, determinant kernel, sampling rules, growth bisection,
recovery algorithms and production inputs are unchanged. Invalid modes,
nonfinite coefficients, negative coefficients/floor, invalid cap/floor order,
degenerate intervals and scaled horizontal contours are rejected. Fixed
asymmetric intervals remain exact. Optional real bounds may be omitted only
in scaled mode.

Per-point `.bounds` files contain `kperp kpar omega_min omega_max`; option 3
uses `<run>.nyquist.bounds`, and options 4/5 use
`<run>.nyquist.point_NNNNNN.bounds`. Existing numeric output columns retain
their order and meaning. Fixed-mode shared headers are unchanged. Scaled
headers refer to the per-point sidecars.

## Mathematical and integration checks

The Python unit-test wrapper also passes via `unittest` and is collected by
the repository's existing pytest CI command.

- Focused unit tests pass at `-O0` and `-O3` with bounds checks and
  invalid/zero/overflow traps: asymmetric fixed bounds, total wavenumber,
  floor/linear/quadratic/cap branches, seven requested examples, propagation
  limits, nested recalculation, invalid and degenerate inputs, large finite k.
- Existing scalar winding kernel: **306 checks, zero failures**; debug and
  optimized results agree.
- Existing mathematical growth/cache tests: **10,056 checks pass**.
- Focused MPI regression: default and explicit fixed modes match an executable
  built from the unmodified base commit in samples and growth histories
  exactly; summaries match after excluding timing, input identities and the
  five new namelist entries.
- Focused MPI regression: option 3, all five option-4 coordinate families,
  and a nested option-5 scan match independent contours with each computed
  window supplied as fixed bounds, including exact saved samples.
- Focused MPI regression: fastest and optional all-root recovery both succeed
  at an earlier winning point and report that point's domain, distinct from
  the last point's domain. Invalid namelist and unsupported geometry cases
  fail before determinant work.
- Existing A2 integration and physical regressions pass, including the
  ordinary legacy operations and unmodified-reference comparison.
- Existing B2 plane-coordinate/physics/fault regressions pass.
- Two older suites contain stale expectations and stop early. The growth
  suite's `strip_budget` expects a strip failure but exhausts its initial
  budget (`growth_status=2`, `A1_status=4`). The unchanged baseline produces
  the identical scientific summary: 650 requests, 470 determinant calls,
  180 cache hits. The line suite passes coordinate and independent-point
  comparisons, then expects physical/logical work 5005/8690 at its reference
  point; both current and unmodified executables give **5539/10142** with the
  same winding, bracket, iterations and all other scientific columns. These
  fixtures were retained without changing solver settings or expectations.
  See `baseline_fixture_checks.txt` and `test_logs/`.

Requested electron-reference examples (the unit test uses the full floor):

| K | W |
|---:|---:|
| 0.01 | 0.00544662309368 |
| 0.03 | 0.015 |
| 0.1 | 0.05 |
| 0.3 | 0.18 |
| 0.5 | 0.5 |
| 1 | 2 |
| 3 | 2 |

## Electron comparisons

The small suite reuses `validation/electron_nyquist_smoke/final_*.in`.
Electrons have `n=1,q=-1,m=1`; isotropic protons have `n=1,q=1,m=1836`,
`beta_parallel=1,alpha=1`; both populations have zero drift. Native units
are `d_e` and `|Omega_e|`, with `vA/c=0.01`. Electron cases are isotropic
`(beta_parallel,alpha)=(3,1)`, firehose `(3,0.5)` including parallel and
oblique points, stronger parallel firehose `(8,0.2)`, whistler `(3,2)`, and
high-beta stress `(100,4)`. Here alpha is `Tperp/Tparallel`.

Every pair changes only `nyq_omega_range_mode`. Harmonic ceilings/cutoffs,
Nyquist tolerances, imaginary bounds `[1e-8,0.5]`, logarithmic growth tolerance
`1e-3`, and fastest-root recovery remain identical. All-root recovery remains
off in the electron suite, matching the existing final smoke inputs; it is
exercised independently by the focused regression. Each calculation uses
**four MPI ranks**, one BLAS/OpenMP thread, and two identical scan endpoints
so that the existing scan-only root recovery can operate at each selected
wavevector. There are no large grids.

`comparison.csv` records equilibrium/wavevector, effective bounds, process and
stage statuses, unstable-root counts, growth brackets, recovered root,
contour/recovery/total determinant calls, external wall time, and scaled/fixed
ratios. Counts refer to one of the duplicate endpoints; work and wall time
include both contours and one recovery. Calls count collective determinant
evaluations, not four times the coordinator count. Empty growth/root values
mean unavailable. Zero accepted winding means no unstable root in the
prescribed domain above the lower imaginary bound, not global stability.

The first exploratory run is retained in `results/`, `pilot_comparison.csv`
and `pilot_run.log`. It revealed exact-parallel eigenvector diagnostic
failures despite accepted contours and recovered roots, and an oblique
fixed-window recovery exceeding its 180-second wall allowance. The final
suite uses nearby `kperp*d_e=0.001` for the additional whistler/stress/parallel
firehose checks and a 360-second wall allowance. This changes neither solver
settings nor the frequency formula. Its calculations run sequentially after
the regression jobs finish. The original exact-parallel results are retained
as limitations, not classified as stable.

## Results and performance

All 15 pairs (30 four-rank calculations) completed within the final wall
allowance. Initial contours and growth stages converged everywhere; 29
processes exited successfully. Thirteen pairs agree on counts, and twelve
pairs give a complete reliable comparison: ten have zero counts in both
domains and two recover the same unstable roots. One fixed oblique firehose
recovery fails despite an accepted count and growth bracket. Two pairs
exclude fixed-window instabilities.

| Electron case; `(kperp,kpar)` | Scaled W | Counts fixed/scaled | Growth fixed/scaled | Evaluations ratio | Runtime ratio |
|---|---:|---:|---:|---:|---:|
| Firehose; `(0.5,0.3)` | 0.68 | 1 / 1 | unavailable / 0.011149273 | 0.4600 | 0.4437 |
| Whistler; `(0.001,0.3)` | 0.180002 | 2 / 0 | 0.103506902 / unavailable | 0.0299 | 0.2596 |
| Whistler; `(0.001,0.5)` | 0.500002 | 2 / 2 | 0.210902654 / 0.210902654 | 0.9962 | 1.0734 |
| High-beta; `(0.001,0.03)` | 0.015008331 | 2 / 0 | 0.016310154 / unavailable | 0.0363 | 0.2718 |
| High-beta; `(0.18,0.24)` | 0.18 | 2 / 2 | 0.206745663 / 0.206745663 | 0.9726 | 1.0178 |

The two reliable recovered-root matches differ in growth by at most
`4.2e-15` and in absolute real frequency by at most `1.2e-14`, well inside
the existing growth brackets. Opposite real-frequency signs are the equally
growing partners of these drift-free symmetric equilibria; both actual
signed frequencies are retained in the CSV.

For the twelve fully reliable matching comparisons, median scaled/fixed
determinant work is **0.8761** (range 0.8280–1.0000), and median external
wall time is **0.9714** (range 0.8210–1.1138). The two successful unstable
comparisons reduce evaluations by only 0.4% and 2.7%, and are slightly slower
in wall time. At cap-limited `K=1`, both methods make exactly the same number
of evaluations; apparent runtime differences there are measurement noise.
These are single small runs including MPI startup, not repeated performance
benchmarks. The firehose ratio compares successful scaled recovery with an
unsuccessful fixed recovery and is not an accuracy-certified speedup. The
two domain-exclusion ratios must not be interpreted as useful speedups.

The whistler exclusion has a reliable fixed root
`|omega_r|=0.2229267534`, `gamma=0.1035069020`, outside `W=0.180002`.
The high-beta exclusion has `|omega_r|=0.2156994314`,
`gamma=0.0163101542`, outside `W=0.0150083310`. In each case the scaled
contour converges with zero winding. Independent fixed contours with exactly
these narrow bounds match the scaled contours' counts, brackets, statuses
and evaluation counts. This identifies **domain exclusions**, rather than
unresolved calculations or an implementation mismatch. See
`exclusion_checks.txt` and the supplementary `*_narrow_fixed` inputs.

The oblique firehose fixed contour accepts one root and the growth bracket
`[0.0111492064316,0.0111552397996]`. All nine recovery candidates fail the
existing residual check (`residual_failures=9`, `domain_failures=0`,
`bracket_failures=0`), so its recovered frequency/growth remain unavailable.
The scaled contour also accepts one root, and recovers
`omega_r=-4.75e-17`, `gamma=0.0111492725805`, inside the fixed growth
bracket. This is a **numerical recovery limitation**, not exclusion. The
unmodified executable is checked separately with the same fixed input;
it reproduces the same failure, with every scientific/counter scan column
and every non-timing recovery field identical. This confirms that the
limitation is pre-existing; see `baseline_firehose_check.txt`.

## Interpretation and restart recommendation

Do not count an excluded instability as a speed improvement. A converged
zero winding in the narrower domain cannot certify the larger domain.
The standalone `verify_exclusions.py` script checks discrepancies with an
independent fixed contour set to the same narrow interval; fixed recovered
roots outside that interval establish a domain exclusion. Recovery or
sampling failures are reported separately and retained as unresolved.

For a restart after review, retain `nyq_omega_range_mode='fixed'` (or omit the
new option), `nyq_omega_min=-2.d0`, `nyq_omega_max=2.d0`, and the existing
imaginary bounds, tolerances, harmonic settings and recovery options.
The small validation does not establish sufficiency of even that fixed
domain for every possible equilibrium. Preserve unresolved point flags.
Continue using the existing electron inputs' all-root setting `F` until its
separate solver limitations have been reviewed.

The proposed `k_scaled` coefficients can be used for further isolated pilots
in tested subdomains, with periodic fixed-domain cross-checks. They should
not replace the real-frequency bounds for the full anisotropy campaign on
the strength of these tests. No new universal coefficient is inferred from
this limited sample, and no discrepancy was repaired by changing unrelated
solver settings or automatically widening a window.
