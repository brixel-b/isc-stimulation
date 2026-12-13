# Pre-registration v15 (APPROVED by Bernard 13 Dec 2026 16:18; tagged v15-prereg-20261213 before any v15 code or result)

Route B (Bernard 14:30): v15 = log-conditioned fracture generator + interval conditioning in scaled units + recalibration, then
Phase 2a (global calibration), Phase 2b (baseline inversion), P2M and Phase 3. Choices approved by Bernard 16:07 ("yes"): Phase 2a/2b
labels; truncation correction as primary; no terminations; conditioning radius 2 m in calibration and inversion.
The frozen v13 chain (tag v13-final-20261213) is not touched: v15 uses new files, folders and tags only.

## 1. Fracture generator (concept_model_v15.py; inputs frozen in field_analysis/gen_v15, commit acba7d2)
Source: INJ1, INJ2, PRP1-3 structure logs (197 open, 39 quartz-filled; 187 m). Terzaghi weights capped at 10 deg; in-section stereology
(P21 = sum w |n x ns| / L); trace angles in the model convention (checked: logged S1/S3 picks project at 99-138 deg = model fault traces).
- Truncation to the model size range: logged intensity counts fractures of all sizes; the model generates l >= lmin. Factor
  (l0/lmin)^(alpha-2) with l0 = 0.15 m (borehole diameter: smallest fracture that leaves a full televiewer trace):
  background 0.566 (lmin 1 m, alpha 2.3), damage zones 0.548 (lmin 0.5 m, alpha 2.5).
- Background: in-section P21 of open fractures 0.818 x 0.566 = 0.463 m-1; sealed fraction 0.32 (logs, > 3 m from the faults);
  total background P21 0.681 m-1. Orientation: resampled from the weighted (w |n x ns|) in-section angles of open fractures > 2 m from
  the nearest S1/S3 pick (n = 49), Gaussian jitter sd 5 deg.
- Damage zones: excess P21(d) = A exp(-d/beta), d = perpendicular distance to the fault trace.
  S1: A = 1.723 x 0.548 = 0.944 (open), sealed 0.09 -> total 1.037; beta 0.64 m.
  S3: A = 2.757 x 0.548 = 1.511 (open), sealed 0.02 -> total 1.541; beta 1.02 m.
  Orientation: resampled from open fractures <= 2 m from an S1 pick (n = 80) or an S3 pick (n = 68), jitter 5 deg.
- Lengths unchanged: power law, background alpha 2.3, 1-40 m; damage zones alpha 2.5, 0.5-8 m. No terminations (limitation).
- Transmissivity unchanged (M14 off-fault trend + scatter, cores from shear-zone intervals), times the 2D scaling factor.
- (1b) Sealed fractures (quartz-filled in the logs) get log T = -15 (impermeable). CHANGE from v13: there the M14 trend overwrote every
  sub-cell, so the 30 % flagged sealed carried the same T as open ones (descriptive check fe5cb00, network 27: median log T -6.61 sealed
  vs -6.69 open). v13 was therefore effectively an all-open network.
- Interval conditioning in scaled units (as v14): interval cells = measured pulse T x 10^F / n fractures, R_INT = 2 m.

## 2. Checks before any result (implementation verification, pass/fail; reported)
Over 16 networks: (i) in-section angle distribution of generated open background / S1 / S3 traces vs the input: KS distance < 0.10;
(ii) generated P21 (background, near-fault profile) within +-15 % of the specified values (median over networks);
(iii) model fracture frequency along the five projected boreholes (p10_check method) vs logged frequency x truncation factor:
reported, no pass/fail (sampling the logged depth ranges only); (iv) IV_COND=raw with the v13 generator reproduces v13 exactly.
(v) CONNECTIVITY STOP RULE (added 16:16, Bernard "yes"; the open intensity comes directly from the logged open fractures, but the
sealed fractures are now impermeable (see 1b) and the sub-parallel log orientations may disconnect the 2D section): over 16 networks
(seeds 3-18), with the v13 calibrated settings (F +3.5, H 5 m, point source) and prior-centre multipliers, report p/p_c of the open
network (v13 vs v15) and the share of field-responding cross-hole pairs (link table v12) that respond in the model (dp_end >= 0.03 kPa).
If the median share is < 0.5, STOP before Phase 2a and report to Bernard (options: 3D check; wider orientation scatter justified by
pick uncertainty; state that the 2D section cannot represent this network). Otherwise continue.

## 3. Phase 2a: global calibration (run_v15_calib.py = run_v13_calib.py protocol)
Objective unchanged: median over seeds 3-8 of dlogT^2 + dlogS^2 + logdp^2 + 4 (1 - resp)^2 (link table v12). Free: 2D scaling factor F
(grid -0.5..4.0 step 0.5, extended by 0.5 at an edge up to 4 times), H (5/10/20/40 m), source (line/point). BC tunnel, TUN_BUF 1.5.
Changes from v13 (both approved): v15 generator; R_INT 2 m (v13 calibration used 0.5 m).
STOP after Phase 2a: results reported to Bernard before Phase 2b (no rule change without a written amendment).

## 4. Phase 2b: baseline inversion (p2_v15.py = p2_baseline.py with model and output paths changed)
19 unknowns, prior N(0,1), bounds +-3, floor 0.35, variant B hold-out (9 PRP pairs), 8/8/2 starts, RML first 4 admissible x 10
(central Jacobian), twin network 47 x 10. Selection: same rule (<= 2 fitted pairs without response at the prior centre), pool 27-50,
first 10. Readouts as in Phase 2 + interval multiplier (expected near 0) and misfit vs v13.

## 5. Connectivity metrics (P2M) and Phase 3
P2M: p2m_metrics.state_metrics and readings R1-R6 unchanged (out/p2m_v15).
Phase 3: p3_prereg.md unchanged except (a) increments in field-equivalent apertures: each cell's field-equivalent aperture is its
model aperture / 10^(F/3); H-db 46 um, the C4 bound 0.1 mm and the replay act on that, i.e. model increment = db x 10^(F/3);
(b) SECONDARY variant (sensitivity, no verdicts): measured interval dlogT applied as a uniform multiplier on every cell of the patch.

## 6. Sensitivities (descriptive, no verdicts): Phase 2a + P2M at the calibrated settings with the prior-centre multipliers
S-a: no truncation correction (all logged intensity to model-size fractures). S-b: length exponents -0.3 (bg 2.0, dz 2.2; factors 1.0,
0.786). S-c: +0.3 (bg 2.6, dz 2.8; factors 0.32, 0.382). S-d: sealed fractures conducting (v13 behaviour; upper bound on connectivity). Reported: calibrated F, p/p_c, R3 and R5 directions.

## 7. Reporting
v15 is the primary chain for the paper; v13 reported as superseded (interval choke; unconditioned generator). Tags: v15-prereg-<date>
before any v15 result; v15-2a-results, v15-2b-results, p2m-v15-results, p3-v15-results after. Outputs: out/*_v15/, frozen (chattr +i,
SHA-256 manifests).
