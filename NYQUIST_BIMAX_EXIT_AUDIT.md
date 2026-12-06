# Bi-Maxwellian Nyquist winding and exit audit

## Scope and result

This is a source and existing-output audit. No scientific input, production source, output, or validation fixture was changed. No scan or single-point reproduction was run: the recorded failure mechanism is identifiable from the scan rows and A1 source. The physical reason for the disagreement of A1's global phase passes cannot be recovered from the saved data, because phase histories and determinant samples were not retained for scan points.

`STOP 1` is rank 0's intentional final report of a nonzero aggregate Nyquist status after MPI finalization, not evidence of an MPI crash. Both saved scans reached all 1,089 requested points. Their accepted results are all winding zero; 13 other points have unaccepted A1 contours and therefore `NaN` windings. No accepted nonzero winding was recorded. An accepted zero establishes a numerical boundary count on the specified finite rectangle, not stability outside that rectangle or convergence of the underlying physical model.

## Inputs and provenance

Both **current** inputs request `scan_option=5`, `n_scan=2`: a logarithmic wavevector plane with scan type 3 varying `k_perp` on the outer axis and type 4 varying `k_par` on the inner axis. Each scan has `ns=32`, `nres=1`, hence 33 × 33 = 1,089 points, including endpoints. The comments saying “9 x 9” and the `bM-test` name do not describe these current grids; these are not short tests. `bM-test` spans `(k_perp,k_par)=(0.01,0.03)` through `(10,0.3)`. `bM` spans `(0.00310560584984,0.01035201949947)` through `(3.10560584984,10.35201949947)`. The outer and inner coordinates are independently logarithmic.

The species and numerical settings are otherwise identical in the current files. All five species have `use_bM=T`, `relat=F`, `ff=1`, `log_fit=T`, `bM_nmaxs=500`, and `bM_Bessel_zeros=1e-50`. The analytic NHDS susceptibility is selected in [ALPS_fns.f90](src/ALPS_fns.f90#L339); numerical VDF integration is bypassed. `nperp=200`, `npar=401`, `Tlim=1e-4`, `Bessel_zero=1e-40`, `positions_principal=3`, and `n_resonance_interval=100` are present but do not make these numerical-VDF calculations. `vA/c=1e-4`, `profile_startup=T`, and `writeOut=T` are common.

| Species | Density `n` | Charge `q` | Mass `m` | `bM_betas` | `bM_alphas` | `bM_pdrifts` |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 1 | +1 | 1 | 0.0898395937438 | 2.339998275282 | +0.1346235370566 |
| 2 | 0.07164307717335 | +1 | 1 | 0.01151563281023 | 1.120012865032 | -0.5915534420266 |
| 3 | 0.06758854028984 | +2 | 4 | 0.1327452222747 | 0.8971716291860 | -0.5273993662102 |
| 4 | 0.02164743814622 | +2 | 4 | 0.01215745871737 | 0.9087162622752 | -1.121423761725 |
| 5 | 1.250115034045 | -1 | 0.00054466 | 0.2241188310194 | 0.6567986982607 | +0.00002713541638337 |

The charge sum `Σnq` is about `4.7e-13`. Using the code's analytic current convention `Σnq * bM_pdrifts/m` ([ALPS_fns.f90](src/ALPS_fns.f90#L168)), the parallel-current sum is about `1.7e-14`. Thus the supplied rounded parameters are charge neutral and current balanced to their precision. `bM_betas` and `bM_alphas` are the supplied thermal/anisotropy controls; they were not converted into a different temperature convention for this audit.

Both current inputs specify the same unnormalized rectangle: `omega=[-10,10]`, `gamma=[1e-4,0.1]`, initial intervals 8, maximum evaluations 200,000, and `nyq_save_samples=F`. Unset A1 defaults in [ALPS_nyquist.f90](src/ALPS_nyquist.f90#L17) include maximum depth 24, maximum global passes 6, phase limit 0.7, curvature limit 0.15, and phase/integer agreement tolerance `1e-8`. Both **current** inputs set `nyq_find_max_growth=T`, logarithmic growth spacing, relative tolerance `1e-4`, and 32 growth iterations.

**Output provenance caveat:** the saved `bM.nyquist.scan` header says `growth_requested=F`, and every row has growth status `-1`. This contradicts current `bM.in`, which says `T`. `bM.in~` records `F`, but also records `ns=8`; the saved output is 33 × 33. It therefore reflects an intermediate input state, not either complete file as now present. The saved grid coordinates and all initial-contour settings match the current 33 × 33 `bM` input, so its initial-winding evidence is relevant, but it cannot establish the growth-search results or final status for a fresh run with the **current** `bM.in`. The `bM-test` scan header (`growth_requested=T`) matches its current input. Input modification times and exact run provenance should be retained when interpreting these artifacts.

## A1, scan, and exit trace

In [ALPS.f90](src/ALPS.f90#L145), option 5 calls `run_nyquist_scan(operation_status,...)` and jumps to finalization. The driver builds 1,089 coordinates in outer-major order ([ALPS_nyquist_driver.f90](src/ALPS_nyquist_driver.f90#L436)), broadcasts each wavevector, updates the species setup, and calls `run_nyquist` on every rank ([ALPS_nyquist_driver.f90](src/ALPS_nyquist_driver.f90#L551)). Rank 0 evaluates the A1 contour or growth search; each uncached determinant request is broadcast to all workers, which enter `disp` collectively. A stop command releases them after each point. The driver reduces determinant call counts and broadcasts point status ([ALPS_nyquist_driver.f90](src/ALPS_nyquist_driver.f90#L151)).

A1 uses repeated full-path passes with finer and, on odd later passes, shifted grids. It accepts only after the latest phase agrees with the previous two within `1e-8` and the winding is near an integer ([ALPS_nyquist.f90](src/ALPS_nyquist.f90#L170), [ALPS_nyquist.f90](src/ALPS_nyquist.f90#L209)). Status 6 is `nyq_no_agreement`: all six global passes ended without acceptance. The failed rows reached only depth 16 and fewer than 6,100 logical evaluations, so neither the depth-24 nor 200,000-evaluation limit caused their failure. Evaluator status 0 rules out a reported determinant/evaluator failure. A1's unaccepted latest or partial phase is not a valid integer count.

For each point, `run_nyquist` sets point status 1 if the initial result did not converge; for growth-enabled points it also requires growth status `growth_ok` or `growth_no_roots` ([ALPS_nyquist_driver.f90](src/ALPS_nyquist_driver.f90#L208)). The scan writes the winding only when `integer_accepted` **and** `converged`; otherwise it writes the literal `NaN` and increments unresolved count ([ALPS_nyquist_driver.f90](src/ALPS_nyquist_driver.f90#L567)). Any nonzero point status latches aggregate `operation_status=1`; numerical failures do not stop the scan ([ALPS_nyquist_driver.f90](src/ALPS_nyquist_driver.f90#L595)). Both summaries report `evaluated_points=1089`, `scan_status=1`. Rank 0 broadcasts this status, MPI finalizes, ALPS prints `Finishing ALPS`, then executes `if (proc0.and.operation_status/=0) stop 1` at [ALPS.f90](src/ALPS.f90#L205). Each one-line input log says `Operation failed; see diagnostic status.` This exit agrees with the saved failed point outcomes. It is a scientific/numerical nonconvergence report, not a launcher or runtime failure.

## Recorded windings and failures

| Saved run | Accepted zero | Accepted nonzero | Unaccepted/`NaN` | Growth result |
|---|---:|---:|---:|---|
| `bM-test` | 1,085 | 0 | 4 | 1,085 `growth_no_roots` (status 1); four `growth_initial_failed` (status 2) |
| `bM` | 1,080 | 0 | 9 | Disabled in the saved run; status `-1` for all points |

Every zero row has `A1_status=0` and `point_status=0`; it is an accepted zero, not a placeholder. Every failed row has `A1_status=6`, `point_status=1`, `evaluator_status=0`, six attempted global passes, **zero accepted passes/counts**, maximum refinement depth 16, and equal minimum/maximum determinant calls across ranks. The scan's `refinements` and `passes` columns refer to the growth result when growth is enabled; for these four failed `bM-test` points, growth stops at its failed initial contour, so they equal the initial A1 diagnostics. These counts are attempts, not accepted passes. No failed determinant evaluation is recorded. Minimum sampled determinant magnitude is unavailable: samples were disabled and the scan format does not save that metric. There is no basis to claim the determinant approached zero or that the rectangle omitted a root.

| Run | Point; grid index | `(k_perp, k_par)` | Logical requests; determinant calls | Refinements |
|---|---|---|---:|---:|
| `bM-test` | 72; (3,6) | (0.0153992652605949, 0.0429903771071089) | 6,028; 4,394 | 998 |
| `bM-test` | 82; (3,16) | (0.0153992652605949, 0.0882818152862784) | 5,742; 4,252 | 855 |
| `bM-test` | 115; (4,16) | (0.0191095297497044, 0.0882818152862784) | 5,742; 4,246 | 855 |
| `bM-test` | 148; (5,16) | (0.0237137370566166, 0.0882818152862784) | 5,746; 4,250 | 857 |
| `bM` | 11; (1,11) | (0.00310560584984, 0.0896447956126874) | 5,776; 5,776 | 872 |
| `bM` | 44; (2,11) | (0.00385386356907789, 0.0896447956126874) | 5,772; 5,772 | 870 |
| `bM` | 77; (3,11) | (0.00478240482765415, 0.0896447956126874) | 5,760; 5,760 | 864 |
| `bM` | 110; (4,11) | (0.00593466673783735, 0.0896447956126874) | 5,758; 5,758 | 863 |
| `bM` | 143; (5,11) | (0.00736455205245960, 0.0896447956126874) | 5,764; 5,764 | 866 |
| `bM` | 176; (6,11) | (0.00913895073291869, 0.0896447956126874) | 5,800; 5,800 | 884 |
| `bM` | 209; (7,11) | (0.0113408690581284, 0.0896447956126874) | 5,758; 5,758 | 863 |
| `bM` | 242; (8,11) | (0.0140733126539723, 0.0896447956126874) | 5,770; 5,770 | 869 |
| `bM` | 275; (9,11) | (0.0174641050911793, 0.0896447956126874) | 5,734; 5,734 | 851 |

The relevant saved evidence is in [bM-test scan](solution/SPANi-250320-210001-v08f_nyquist_bM-test.nyquist.scan), [bM-test summary](solution/SPANi-250320-210001-v08f_nyquist_bM-test.nyquist.summary), [bM-test data](solution/SPANi-250320-210001-v08f_nyquist_bM-test.nyquist.dat), [bM scan](solution/SPANi-250320-210001-v08f_nyquist_bM.nyquist.scan), [bM summary](solution/SPANi-250320-210001-v08f_nyquist_bM.nyquist.summary), and [bM data](solution/SPANi-250320-210001-v08f_nyquist_bM.nyquist.dat). The `.dat` fourth column is `gamma_max`, not winding. Its `NaN` is expected for accepted-zero rows with no growth bracket and for the saved `bM` run with growth disabled; it does not signify a failed A1 count.

## Six-rank MPI assessment

The main program permits an even rank count above two ([ALPS.f90](src/ALPS.f90#L78)). For these five analytic species, `determine_nmax` sets `nmax=1` for each. With six ranks, `split_processes` assigns one worker per species, each `nlim=[0,1]` ([ALPS_fns.f90](src/ALPS_fns.f90#L4130), [ALPS_fns.f90](src/ALPS_fns.f90#L4241)). Every worker owns the `n=0` branch and calls the full analytic `calc_chi` for its species, rather than treating the assigned `n=1` as a separate analytic harmonic. There are no idle workers or uninitialized zero-harmonic analytic species in this six-rank layout. `disp` then participates in its collective reduction; the scan's `rank_calls_min` equals `rank_calls_max` at all 2,178 saved point rows, including all failures. No rank-call mismatch or evaluator error is reported. This supports correct six-rank participation and status propagation for the recorded runs.

Four ranks is not a required baseline here. The legacy splitting formula starts with one worker per species, already five workers, so a four-rank run of this **five-species analytic** case would not be an equivalent valid comparison without examining or correcting that decomposition. Since the six-rank evidence shows no rank-dependent symptom, no reproduction was run merely to compare process counts.

## Remaining uncertainty and prioritized follow-up

1. **Input/output provenance (workflow defect):** retain the exact input snapshot alongside each output, or add an input checksum to the scan header. Resolve the saved `bM` `growth_requested=F` versus current `bM.in` `T` mismatch before using that output to predict a new run. This is a provenance issue, not an A1 acceptance defect.
2. **A1 nonconvergence (numerical/scientific limitation at these points):** the saved status precisely establishes six-pass phase disagreement, but does not establish whether a near-boundary root, contour choice, determinant conditioning, or sampling behavior causes it. If resolving that mechanism becomes necessary, run one isolated wavevector with unchanged species, contour and tolerances and save its A1 phase history and determinant samples. Inspect minimum determinant magnitude and agreement of the complete-path passes. Keep an unaccepted result as `NaN`; do not turn it into zero or relax thresholds without a separate convergence argument.
3. **Four-rank decomposition (potential implementation defect, separate from this six-rank failure):** audit `split_processes` for `nproc-1 < nspec` before using four ranks with five analytic species. No four-rank result is needed to explain the present `STOP 1`, and no production correction is proposed from these six-rank outputs alone.

The stopping condition is met for the recorded exit and `NaN`/zero windings. The physical cause of the phase disagreement remains bounded to the A1 contour/evaluator behavior at the listed points because the saved artifacts lack per-pass phase and determinant samples.
