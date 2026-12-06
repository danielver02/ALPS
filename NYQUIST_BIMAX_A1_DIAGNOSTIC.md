# A1 phase-agreement diagnostic: five analytic bi-Maxwellians

## Reproduction and provenance

This study follows [NYQUIST_BIMAX_EXIT_AUDIT.md](NYQUIST_BIMAX_EXIT_AUDIT.md) and the existing A1 implementation in [src/ALPS_nyquist.f90](src/ALPS_nyquist.f90). The saved `bM` scan's failed point 176, grid index `(6,11)`, is `(k_perp,k_par)=(0.0091389507329186909, 0.089644795612687400)`. The nearest accepted `Wn=0` at **exactly the same saved `k_par`** is point 308, grid index `(10,11)`, `(0.021671867465380697, 0.089644795612687400)`. Saved control status is A1 0, point 0, evaluator 0, with three passes and 1,466 equal calls on all ranks. Rows between these two `k_perp` positions at that `k_par` are also unresolved; point 308 is the nearest accepted one.

Isolated option-3 inputs are [failed.in](validation/nyquist_bimax_a1/inputs/failed.in) and [control.in](validation/nyquist_bimax_a1/inputs/control.in). They copy the current `bM.in` five analytic species and all plasma/contour/A1 settings, replacing only the wavevector, `scan_option=3`, `n_scan=0`, and `nyq_find_max_growth=F` to match the saved scan's initial-contour run. The rectangle remains `omega_r=[-10,10]`, `gamma=[1e-4,0.1]`; A1 still uses six maximum passes, initial intervals 8, depth 24, 200,000 evaluation limit, and phase/integer tolerance `1e-8`. There is no growth or root search. Both runs used six MPI ranks. Exact SHA-256 hashes of both inputs, the current parent input, the production A1 source and executable, and the validation-only source and executable are retained in [provenance.sha256](validation/nyquist_bimax_a1/provenance.sha256). The production executable hash is `6d16a1a6579f231dab8546550b36686ca43d8386b0a7b6d24fd46099913665d2`.

The unchanged production executable reproduced the failed point with A1 status 6, six pass phases `2π, 2π, 0, 2π, 0, 2π` to rounding, 5,800 determinant calls, evaluator status 0, and exit 1. It reproduced the control as accepted `Wn=0` in three passes, 1,466 calls, evaluator status 0, and exit 0. These match the saved scan rows. Production outputs and logs were retained separately in [validation/nyquist_bimax_a1/production](validation/nyquist_bimax_a1/production), [failed production stdout](validation/nyquist_bimax_a1/failed.production.stdout.log), and [control production stdout](validation/nyquist_bimax_a1/control.production.stdout.log).

For complete pass evidence, a [validation-only A1 source copy](validation/nyquist_bimax_a1/build/ALPS_nyquist.f90) was linked to the existing ALPS objects. Its additions write ordered accepted contour samples, every evaluator request and status, seed metadata, and pass totals; they do not alter A1's refinement, determinant, phase accumulation, or acceptance expressions. Its pass totals and status reproduced the production executable exactly. Complete files are in [failed trace](validation/nyquist_bimax_a1/trace/failed) and [control trace](validation/nyquist_bimax_a1/trace/control), with corresponding validation stdout/stderr logs in the same validation directory. A1's own cumulative/pass phase and an independent recomputation from saved complex samples agree to floating-point roundoff. All phases below are unrounded for acceptance; displayed values are shortened for readability. The diagnostic copy and executable are isolated from `src/`.

## Failed point: all six global passes

The shift is `0.2718281828459 * sin(pi*t)/n` in the seed interpolation on odd passes at and above pass 3; the other passes use the ordinary dyadic seeds. Per-pass requests equal physical determinant evaluations because growth and its cache are disabled. Refinement counts below are **per pass**, derived from cumulative A1 counters. Every pass completed the whole path with evaluator status 0 and maximum depth 16. Minimum `|D|` refers to accepted contour samples, not an inferred root distance.

| Pass | Seeds per edge; offset | Total phase (rad) | Raw winding | `|Δphase|` vs previous two (rad) | Max step (rad) | Refinements | Requests / physical | Min sampled `|D|`; frequency |
|---:|---|---:|---:|---|---:|---:|---:|---|
| 1 | 8; 0 | 6.283185307179588 | 1.0000000000000002 | N/A | 0.692313 | 155 | 374 / 374 | 2.3607185e-9; `0 + 1e-4 i` |
| 2 | 16; 0 | 6.283185307179587 | 1.0000000000000002 | N/A | 0.474275 | 160 | 448 / 448 | 2.3607185e-9; `0 + 1e-4 i` |
| 3 | 32; shifted | 1.53284503146e-15 | 2.4395986e-16 | 6.283185307179585; 6.283185307179586 | 0.469867 | 171 | 598 / 598 | 2.3726195e-9; `-7.21586389799e-6 + 1e-4 i` |
| 4 | 64; 0 | 6.283185307179587 | 1.0000000000000002 | 6.283185307179585; 0 | 0.474275 | 144 | 800 / 800 | 2.3607185e-9; `0 + 1e-4 i` |
| 5 | 128; shifted | -2.28915736193e-16 | -3.6433071e-17 | 6.283185307179587; 1.7617608e-15 | 0.485489 | 153 | 1,330 / 1,330 | 2.3718356e-9; `-6.97802831835e-6 + 1e-4 i` |
| 6 | 256; 0 | 6.283185307179586 | 1.0000000000000000 | 6.283185307179586; 8.8817842e-16 | 0.474275 | 101 | 2,250 / 2,250 | 2.3607185e-9; `0 + 1e-4 i` |

The latest pass at 6 is individually close to an integer, and agrees with pass 4, but differs from immediately preceding pass 5 by about `2π`. A1 requires agreement with **both** previous phases within `1e-8` before integer acceptance ([source](src/ALPS_nyquist.f90#L209)). Pass 3 and pass 5 likewise fail against their preceding dyadic pass. The loop exits after pass 6 with the initialized `nyq_no_agreement` status 6. Thus this is a change of winding estimate between sampling families, not a near-equal estimate rejected solely by the strict `1e-8` threshold. No pass exhausted evaluation or refinement limits.

## Where the phase difference occurs

The rectangle is traversed counterclockwise from `(-10,1e-4)` along edge 1 (lower), edge 2 (right), edge 3 (upper), then edge 4 (left). Edge phases from the ordered determinant samples are:

| Failed pass | Edge 1 lower | Edge 2 right | Edge 3 upper | Edge 4 left | Refinements by edge 1/2/3/4 |
|---:|---:|---:|---:|---:|---|
| 1 | +0.000037876325 | +0.018917161082 | +6.245309825602 | +0.018920444171 | 114 / 0 / 41 / 0 |
| 2 | +0.000037876325 | +0.018917161082 | +6.245309825602 | +0.018920444171 | 117 / 0 / 43 / 0 |
| 3 | -6.283147430855 | +0.018917161082 | +6.245309825602 | +0.018920444171 | 131 / 0 / 40 / 0 |
| 4 | +0.000037876325 | +0.018917161082 | +6.245309825602 | +0.018920444171 | 109 / 0 / 35 / 0 |
| 5 | -6.283147430855 | +0.018917161082 | +6.245309825602 | +0.018920444171 | 125 / 0 / 28 / 0 |
| 6 | +0.000037876325 | +0.018917161082 | +6.245309825602 | +0.018920444171 | 87 / 0 / 14 / 0 |

Only **edge 1 at `gamma=1e-4`** changes by `-2π`. Edges 2–4 are numerically consistent across all passes. The largest localized discrepancy is the interval around `omega_r=-0.078125` to `-0.05859375` on edge 1. In failed dyadic passes 2, 4, and 6, the retained contour has only the two endpoints there, with `D(-0.078125+1e-4 i)≈(1.3133851e-5,-3.0450661e-6)` and `D(-0.05859375+1e-4 i)≈(3.2169573e-5,-3.8769244e-6)`; their apparent phase change is `+0.10788665` rad. Shifted pass 3 has 39 accepted samples inside approximately the same interval and accumulates `-6.17675841` rad. Shifted pass 5 has 41 and accumulates `-6.17894478` rad. It samples `|D|≈2.80e-7` near `omega_r=-0.06815`. The endpoint phases alone therefore hide a nearly complete turn in the determinant image. Individual accepted phase increments remain below 0.5 rad in these passes; the issue is a seed/adaptive-sampling blind spot on the dyadic grids, not a single unwrapped jump exceeding π.

The **global** minimum sampled `|D|` is instead near `omega_r=0` on the same lower edge, `≈2.36e-9`; this location does not explain the alternating pass windings. The accepted control also samples a comparably small global minimum (`≈2.48e-9` near `omega_r=0`) without disagreement. Raw determinant magnitude depends on wave-matrix scaling and is not by itself evidence for a physical zero or good conditioning. No determinant or matrix condition number was saved, so a root on or off the contour is not established by this study.

## Accepted control

The control's three completed passes agree within `1e-15` rad, far below `1e-8`, so A1 accepts zero at pass 3. Requests equal physical evaluations; all evaluator statuses are 0 and maximum depth is 16.

| Pass | Seeds; offset | Total phase (rad) | Raw winding | Max step (rad) | Refinements | Requests / physical | Min sampled `|D|`; frequency |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | 8; 0 | -2.37006594905e-16 | -3.7720771e-17 | 0.692216 | 167 | 398 / 398 | 2.4756148e-9; `0 + 1e-4 i` |
| 2 | 16; 0 | +6.11490025282e-16 | +9.7321660e-17 | 0.446421 | 174 | 476 / 476 | 2.4756148e-9; `0 + 1e-4 i` |
| 3 | 32; shifted | +2.91433543964e-16 | +4.6383089e-17 | 0.469848 | 168 | 592 / 592 | 2.4881058e-9; `-7.21586389799e-6 + 1e-4 i` |

Its edge-1 phase is `-6.283147430724` rad on **all three** passes. Edges 2, 3, and 4 contribute `+0.018917226221`, `+6.245309695367`, and `+0.018920509136` rad, respectively, on all passes. Edge refinements are `126/0/41/0`, `131/0/43/0`, and `128/0/40/0`. In its second pass, 35 accepted samples occupy the same `[-0.078125,-0.05859375]` lower-edge interval and capture about `-5.943` rad there. The control therefore resolves the local rotation even with dyadic seeds.

## Collective and evaluator checks

At the failed point, production and validation runs report `rank_calls_min_max=5800 5800`; at the control, `1466 1466`. These are equal across the coordinator and all five analytic workers. No request has a nonzero evaluator status in the ordered trace; the A1 summary also records `evaluator_status=0` in both cases. Across the failed trace, 1,520 complex-frequency requests repeat a previously requested frequency; their serialized complex determinant values and statuses agree exactly. This is a useful unchanged-susceptibility determinism check, so additional repeated-frequency runs were unnecessary. It does not prove wave-matrix conditioning at unsampled frequencies.

## Conclusion and focused follow-up

The reproduced status 6 is caused by **sampling-dependent integer phase counts on the lower rectangle edge**. The dyadic passes miss a narrow determinant-image loop near `omega_r≈-0.075 to -0.068` and report winding 1; the independently shifted passes resolve it and report winding 0. The adjacent accepted control resolves that rotation consistently. The retained complex values reproduce the phase difference independently, which rules out a reporting-only or phase-accumulator artifact at the precision examined. The saved evidence cannot establish which sampled count is the mathematically correct argument-principle winding without a separate convergence analysis of this contour and analytic determinant.

For subsequent mathematical work, first examine the determinant map and wave-matrix conditioning on this fixed lower-edge interval, then design an A1 convergence criterion that detects loops hidden between seed and midpoint samples. Validate it on these two fixed cases and independent analytic test functions before considering any production change. This diagnostic makes no change to the contour, susceptibility, tolerances, acceptance rule, or production code, and does not convert the unresolved result into zero.
