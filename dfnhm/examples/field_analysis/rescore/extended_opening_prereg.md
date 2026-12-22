# Extended-opening rescoring: pre-registration (22 Dec 2026; APPROVED by Bernard 17:01, "ok")

## Why
The pre-registered rescoring (tag rescore-results-20261222) found that the Phase 3 opening rules do not reproduce the field
cross-hole change: variant A (local 1.5 m patch) changes almost nothing between boreholes; variant B (patch sized to the seismic
area) changes curve shapes (rerouting) in most pairs. Earlier model versions did reproduce the field diffusivity change with openings
that reach farther: v5-v6 (80 um on fractures within 1 m of located events; rotated clouds gave a third) and v9 (patch plus opening
along the stimulated zone with a 5 m decay reach, fitted to the field change). This test asks which opening geometry reproduces
"same paths, faster" on the current calibrated models, measured with the current field methods.

## Question
On M-B and v15, do openings that extend (E1) to the located events or (E2) along the stimulated zone reproduce the field CS
changes (dlogT +0.32, dlogD +0.52), the t50 speed-up (x1.39) and the field's few shape changes?

## Variants (applied as Phase 3 increments, full sequence HS2 -> HS1, field-equivalent units as Phase 3)
- E1, event-located: the v5/v6 rule as audited (opening on fracture segments within 1 m of each stimulation's located events);
  size as Phase 3 (46 um field-equivalent) and, as a second level, the v5/v6 size (80 um).
- E2, extended along the zone: the v9 rule (Phase 3 variant A patch plus opening along the stimulated zone decaying as
  exp(-(d - 1.5)/lambda)), lambda = 5 m (v9 value, not refitted).
- Control: E1 with rotated event clouds (as v5/v6), to separate location from extent.
Nothing is fitted; no network, calibration or rule is changed.

## Method
Identical to rescore_prereg.md: same 18 networks, pairs, rates, record lengths, CS and t50 procedures, readings (CONSISTENT if the
field value is inside the 10-90 % network range; robust if both models agree), primary noise-free, secondary with field noise.
Additional descriptive output: number of shape-changed pairs per network (field: 3 of 22) and whether INJ2-4 -> INJ1-5 changes.

## Not blind, and what it can show
The field values are known, and E2's reach was fitted to the old field target in v9. A CONSISTENT reading therefore shows that an
opening geometry exists in the calibrated networks that reproduces the field change without rerouting; it does not show that this
is how the rock opened. E1 is the stronger test, because event locations are independent data; the rotated control tells whether
location matters or only extent.

## Cost and outputs
About 30 min on 2 cores (reuses rescore_sim.py with new increment rules in a new script). Outputs out/rescore_ext/, frozen;
tags extopen-prereg-DATE before running and extopen-results-DATE after. Requires Bernard's approval (modelling stopped 15 Dec).
