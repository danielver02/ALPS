# Wavevector-dependent frequency windows

`REPORT.md` and `comparison.csv` contain the accuracy and performance results.
The suite is deliberately small. It never calls a production campaign script.
`example_electron.in` is a four-point electron-reference example with all five
new options explicit. The coefficients are proposals, not physical guarantees.

From the checkout root:

```bash
bash validation/k_scaled/run_unit.sh
python3 -m unittest discover -s validation/k_scaled -p test_frequency_bounds.py
bash validation/nyquist/run_tests.sh
bash validation/build_nyquist.sh /tmp/alps-k-build
python3 validation/k_scaled/run_regression.py /tmp/alps-k-build/ALPS /path/to/unmodified/ALPS
python3 validation/k_scaled/run_electrons.py /tmp/alps-k-build/ALPS
```

The MPI scripts use four ranks, one BLAS/OpenMP thread per rank, and isolated
outputs. The focused regression script requires the unmodified executable to
check default/explicit fixed mode against legacy behavior. It covers option 3,
all five line coordinate families, nested option 5, both recovery paths with
an earlier winning point, and invalid namelist values. Temporary paths are
printed. The unit tests run with bounds checks and floating-point traps at
`-O0` and `-O3`.

The electron runner generates paired `.in` files in `results_final/`, with
identical physical and numerical settings except the range mode. Each input
uses a two-point line whose endpoints are identical, because existing fastest
root recovery requires a scan. Counts and bounds in the CSV are for the first
point; evaluation totals and external wall time cover both duplicate contours
and one recovery. Blank growth/root values mean unavailable, not zero growth.
Ratios are scaled/fixed. The 360-second timeout limits only wall time and kills
the MPI process group; it does not change solver tolerances or budgets.

`reference/final_*.in` are copies of the existing
`validation/electron_nyquist_smoke/` inputs in the production checkout.
`reference/proton_recovery.in` is the existing line-regression reference
fixture, used solely to exercise recovery of an earlier winning point.
`results/` and `pilot_comparison.csv` retain the initial exact-parallel checks
and the 180-second oblique recovery timeout. The final suite includes nearby
wavevectors to distinguish exact-parallel eigenvector diagnostics from actual
frequency-domain exclusions. No dispersion or recovery algorithms were changed.

After the electron run, `python3 validation/k_scaled/verify_exclusions.py
/tmp/alps-k-build/ALPS` independently verifies converged count discrepancies
using a fixed interval equal to the scaled interval. `build_provenance.txt`
identifies the final sources, compiler flags and executable. Existing
regression support files and small golden fixtures were copied verbatim from
the original checkout, where they were untracked, so the checks remain
reproducible in this development worktree.
