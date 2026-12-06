# Independent reference winding on the fixed bi-Maxwellian rectangle

## Method and provenance

The two wavevectors and five analytic species are documented in [NYQUIST_BIMAX_A1_DIAGNOSTIC.md](NYQUIST_BIMAX_A1_DIAGNOSTIC.md). The failed point is `(0.0091389507329186909, 0.089644795612687400)`; the accepted control is `(0.021671867465380697, 0.089644795612687400)`. Both use `omega_r=[-10,10]`, `gamma=[1e-4,0.1]`, six MPI ranks, and the unchanged analytic determinant evaluator. Inputs and all source/executable SHA-256 hashes are in [reference provenance](validation/nyquist_bimax_reference/provenance.sha256).

Task A did not edit production source. A [validation-only driver copy](validation/nyquist_bimax_reference/build/ALPS_nyquist_driver.f90) calls the existing collective determinant evaluator after the ordinary unchanged A1 calculation, while all five workers remain in their service loop. It samples the lower-edge patch `omega_r=[-0.085,-0.055]` with 400, 800, and 1,600 uniform intervals and a second grid shifted by `0.37 sin(pi*t)/n` at interior nodes. Both endpoints stay fixed. Ordered complex values and evaluator statuses are retained in [reference samples](validation/nyquist_bimax_reference/samples). The runs and original A1 outcomes are in the adjacent logs and `solution/` directory. No growth or root solving was used.

An independent [analysis script](validation/nyquist_bimax_reference/analyze_reference.py) accumulates `atan2(Im(D_next conj(D_prev)), Re(D_next conj(D_prev)))` after unit scaling. It inserts each dense patch into the **complete ordered rectangle** from the prior A1 diagnostic's failed passes 3–6 and control passes 2–3. The rest of the rectangle is sampled by those independent dyadic and shifted adaptive paths. Edge 2–4 phase contributions were stable across all prior passes; edge 1 outside the patch is also cross-checked by all four complete-path reconstructions. This avoids inferring the winding from the patch alone. Every reconstructed closed path includes the original corner values and has identical first/last complex determinant. Full ordered determinant trajectories with cumulative phase and the complete [convergence table](validation/nyquist_bimax_reference/analysis/convergence.tsv) are retained under `validation/nyquist_bimax_reference/analysis/`.

## Convergence

The local phase is **not** expected to be an integer multiple of `2π`, since its endpoints differ. It converges as follows; both shifted and unshifted grids give the listed value to the displayed precision.

| Wavevector | Patch intervals | Patch phase (rad) | Largest patch phase step, unshifted (rad) | Largest patch phase step, shifted (rad) |
|---|---:|---:|---:|---:|
| Failed | 400 | -6.2117125546769865 | 0.596851 | 0.597079 |
| Failed | 800 | -6.211712554676986 | 0.308391 | 0.301965 |
| Failed | 1,600 | -6.211712554676986 | 0.155144 | 0.155285 |
| Control | 400 | -6.179008068228771 | 0.425083 | 0.430975 |
| Control | 800 | -6.179008068228771 | 0.219977 | 0.219157 |
| Control | 1,600 | -6.179008068228772 | 0.110672 | 0.110469 |

For all 36 complete-path combinations (failed: four A1 base paths × six dense grids; control: two base paths × six dense grids), total phase is within `1.3e-15` rad of zero, corresponding to winding 0. Largest step on a complete path is below `0.60` rad at 400 patch intervals and decreases or remains bounded as the patch is refined; there is no unresolved `π`-scale jump in the retained reconstructed paths. Failed-point patch minimum sampled `|D|` is about `2.86e-7` at 400 intervals and `2.82e-7` near `omega_r=-0.06816` at 800 intervals. The whole contour's minimum is around `2.36e-9` near `omega_r=0`, where the earlier A1 traces had consistent phase behavior. The control likewise has a whole-contour minimum near `2.48e-9`. These raw magnitudes do not by themselves imply roots or matrix conditioning.

The independent reference winding for the failed point on **this prescribed rectangle is 0**. The nearby control is also 0. The finding is supported by both local grid convergence and consistent complete-contour accumulation across dyadic and shifted base paths after patch replacement. It does not establish stability outside the finite rectangle or convergence of the analytic susceptibility itself.

## Task B gate

The reference is sufficiently converged to test an A1 sampling correction. The ordinary A1 run still returns status 6 at the failed point because its dyadic passes miss the lower-edge loop; that failure must not be relabeled zero without making A1 actually resolve and accept the contour.
