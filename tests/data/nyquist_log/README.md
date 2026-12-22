# Optional logarithmic growth search

The plasma and wavevector match the A2/A3 proton-cyclotron reference. `reference.in`
uses gamma=[0.01,0.2]; `default_lower.in` omits gamma_min, using 1e-4. `stable.in`
changes proton anisotropy to 1. Log spacing is explicit; existing files without
this key retain arithmetic bisection and its original bracket.

Logarithmic trials retain an absolute width tolerance of 1e-4. Their original-edge
strip windings must be converted to counts above the trial: W for an upper strip,
N0-W for a lower strip. The compact history records both values and the anchor.

Run `bash validation/run_nyquist_log.sh` to check all accepted trial counts with
independently evaluated uncached full-height rectangles, numerical failure paths
and a validation-only cached full-height baseline. No scan capability is added.
