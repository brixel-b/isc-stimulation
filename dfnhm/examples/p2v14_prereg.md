# Pre-registration: Phase 2 rerun on sitesec_v14, then P2M and Phase 3 (DRAFT 13 Dec 2026, awaiting Bernard's approval)

## Why
The descriptive checks of 13 Dec (commits d569ff3, b34b25e, d65265f) showed that sitesec_v13 conditions the cells within
R_INT = 2 m of each interval to the measured pulse-test T *without* the calibrated M14_SHIFT (+3.5 log) applied to every other
cell, leaving a ~2 m choke at every interval (+2.7 log on the same fractures 2-4 m away). The Phase 2 interval multiplier
(+1.3 to +2.1 log) partly undid it, and it diluted the Phase 3 increments (model interval apertures 3.6x field).
Conditioning in shifted units fits the fitted pairs as well and the held-out pairs better in 10/10 networks (no refit).
Bernard chose (11:35) to fix the model and redo Phase 2 rather than patch Phase 3.

## The one model change
sitesec_v14 = sitesec_v13 + IV_COND ('shifted'): interval cells = measured pulse T x 10^M14_SHIFT / n fractures.
Checks before any result: IV_COND=raw reproduces the v13 portability reference exactly (max diff 0.0); v14 at the best v13 x of
network 27 with the interval multiplier 0 reproduces the descriptive shiftcond misfit exactly (fitted whitened RMS 1.0889).

## Fixed (not re-tuned)
- v13 calibration kept: M14_SHIFT +3.5, H 5 m, point source; tunnel B0; SITE_DX 0.25; TR-BDF2; FEAT_GRID fixed; M14_EPS_LAMBDA 0.5.
  No recalibration: the calibration was made with the choke in place, so the shift may no longer be optimal. Any mismatch is left
  to the 19 multipliers (as in v13) and reported, not tuned away.
- Phase 2 procedure identical to p2_baseline.py (driver p2_v14.py differs only in model, output folder, summary and reference):
  19 unknowns, prior N(0, 1) (now centred on the corrected interval T), bounds +-3, floor 0.35, variant B hold-out (9 PRP pairs),
  8/8/2 starts, RML on the first 4 admissible (10 each, central Jacobian), twin on network 47 (10), same readings and rules.
- Selection: same rule (<= 2 fitted pairs without response at the prior centre), pool 27-50 in order, first 10, re-applied under v14.

## Readouts added (descriptive, no verdict)
- Fitted interval multiplier: median and range over the 10 best fits (expectation: near 0 if the choke was the reason for +1.8).
- Whitened RMS fitted / held-out per network vs v13.

## Then, unchanged rules on the v14 baseline
- P2M: p2m_metrics state_metrics and readings R1-R6 exactly as pre-registered 12 Dec, outputs out/p2m_v14.
- Phase 3: p3_prereg.md (tag p3-prereg-20261213) exactly, with ONE amendment of units (proposed here, to be approved):
  every aperture increment is applied in model units, i.e. scaled by 10^(M14_SHIFT/3) = 14.68 so that a field opening maps onto the
  model in the same way as the field T does: H-db 46 um -> 675 um; C4 bound 0.1 mm -> 1.47 mm; the measured-db replay likewise.
  Equivalent at the interval cells to imposing the field change in log T. Verdict rules, ensemble, extents A/B, order, metric C,
  attribution rule and field tests (i)-(iii), predictions P1-P4 unchanged. Outputs out/p3_v14.
  Exact at the interval cells (reproduces the field (b0+db)/b0); off the intervals (extent B, 4.7-9.5 m) it assumes M14_SHIFT acts
  as a uniform aperture scaling, which the data cannot test (the shift also stands in for missing 3D connectivity).
- Phase 3 SECONDARY variant (sensitivity only, no verdicts; PROPOSED 11:41, not approved: Bernard's "Defensible" was a question, not an approval): every cell of a patch gets the measured
  interval dlogT of that stimulation as a uniform T multiplier (no aperture mapping; assumes uniform gain over the patch), same
  extents, order, ensemble and metrics. Reported beside the primary: if both agree, extent-B conclusions are robust; if not, they are
  stated as convention-dependent. The primary variant is the scaled-db one, fixed now, before any run.

## Reporting
v14 is the primary baseline for the paper; v13 results stay frozen and are reported as superseded, with the reason above.
Tags: p2v14-prereg-<date> before running; p2v14-results-<date>, p2m-v14-results, p3-v14-results after.
