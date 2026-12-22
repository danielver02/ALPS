# Nyquist plane fixtures (option 5)

Use four MPI ranks and the existing warm, nonrelativistic analytic backend.
`mirror_plane.in` uses beta_parallel=10 for protons and electrons, proton
anisotropy 2, isotropic electrons, equal densities, physical mass ratio, no drifts
and vA/c=1e-4. It samples kperp=0.2,0.3,0.4 (outer) and kpar=0.04,0.05,0.06
(inner), in outer-major order. `reverse_plane.in` swaps the directions.
`stable_plane.in` changes only proton anisotropy to one.

All frequency rectangles are [-0.05,0.05] x [1e-4,0.08], with log growth spacing,
relative tolerance 1e-4 and the existing explicit A2/A3 validation depth 32.
The remaining A1 sampling defaults are unchanged. The central mirror growth
reference is 0.0381697286245976 from the ordinary root calculation.

Build with `bash validation/build_nyquist.sh /tmp/new-plane-build`; create a
fresh working directory containing `solution/` and `distribution/`, copy the input
there, then run `mpirun --oversubscribe -np 4 /tmp/new-plane-build/ALPS mirror_plane.in`.
No guesses or maps are needed, even though the fixtures deliberately set their
ordinary selectors. The `.nyquist.dat` columns are kperp, kpar, original-box winding
and converged bracket midpoint. Missing counts/estimates are NaN, not zero.
Detailed output appends one-based outer/inner indices to the 26 B1 columns.

The `*.coordinates` observations were captured from the actual pre-B2
`om_double_scan` before option-5 execution was enabled. A copied main used the
already existing B1 corrected reader and then selected ordinary plane traversal;
root solving and Bessel work were bypassed only in the observer. The new coordinate
helper did not generate these reference data. They cover both Cartesian orders,
linear/log/mixed spacing, polar/magnitude/skew combinations and nres > 1.

`magnitude_component.legacy.coordinates` additionally records the uncorrected
legacy option-2 reader. Its discrepancy from the corrected fixture is the known
B1 magnitude-endpoint bug: the final perpendicular endpoint is about 0.64223227
instead of 0.45. The option-5 correction is explicit; options 1/2 are unchanged.
Other non-Cartesian inner increments are fixed by the reader once and translated
from each outer point; they are not recalculated to hit a common absolute target.

`bash validation/run_nyquist_plane.sh` runs the coordinate checkpoint before any
Nyquist plane calculation, then physical, independent scalar/line, reverse-order,
output-format and collective failure checks. `ALPS_B2_REFERENCE_SOURCE` optionally
identifies a pre-B2 source snapshot for the copied observer;
`ALPS_REFERENCE_EXE` enables byte comparisons of option-4 scientific outputs.
Both runners accept the compiler/MPI overrides used by B1. All generated builds,
observer/fault variants and outputs live in isolated external temporary directories.
