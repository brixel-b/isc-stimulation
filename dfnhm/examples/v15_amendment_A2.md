# Amendment A2 to v15_prereg.md: two baseline conceptual models (DRAFT 13 Dec 2026 22:00; agreed in principle by Bernard 21:57
"ok sounds good"; criteria below to be confirmed before tagging; nothing run)

## Why
The calibrated v15 baseline (Phase 2a + A1: 2D scaling factor +2.0, H 40 m, point source) reproduces the borehole-log fracture
statistics in the section but fits the global field statistics worse than v13 (score 1.01 vs 0.60; transmissivity -0.66 log,
diffusivity -0.41, pressure -0.70; late arrivals; two of ten networks near disconnection; geometric p/p_c 0.85 vs 1.02).
Interpretation: a 2D section of a mostly sub-parallel 3D network loses the out-of-plane cross-connections that make the rock connected;
v13's crossing sets (60/140 deg) acted as a proxy for that missing 3D connectivity, so v13 fitted better for the wrong reason.
Neither model is "the site": v15 = data-conditioned but under-connected in 2D; v13 geometry = over-connected but hydraulically closer.
Standard treatment: conceptual-model (structural) uncertainty, bracketed by two end-member models.

## The two baselines
- M-A (v15): as calibrated (tags v15-2a-results-20261213, v15-A1-results-20261213).
- M-B (corrected v13): sitesec_v15 with GEN=v13 (v13 generator: 60/140 deg sets, v13 intensities) and SEALED_IMP=0 (v13 behaviour:
  the trend sets T for every fracture), but with both fixes: interval conditioning in scaled units (IV_COND=shifted) and overlapping
  zones split by nearest interval (IV_NEAREST=1); R_INT 2 m.
  M-B needs its own Phase 2a: same protocol as v15 (calib_v15.py, seeds 3-8, objective unchanged, BC tunnel, TUN_BUF 1.5), with the A1 H grid
  (5, 10, 20, 40, 60, 80, 120 m) from the start and the scaling-factor edge extension.

## Then, for each model separately
Phase 2b (p2_baseline protocol: selection rule on pool 27-50, 19 unknowns, prior N(0,1), floor 0.35, variant B hold-out, 8/8/2 starts,
RML first 4 admissible x 10, twin network 47 x 10), P2M (R1-R6) and Phase 3 (p3_prereg + the v15 unit amendment + secondary variant).

## Acceptance criteria per model after Phase 2b (to be confirmed by Bernard)
(a) the selection finds 10 admissible networks in the pool 27-50; (b) twin coverage VALID by the existing rule; (c) median held-out
whitened RMS over the 10 best fits <= 1.5 (v13 frozen: 1.35). A model failing any criterion is reported as a sensitivity case, not as
evidence.

## Reading (stated in advance)
A conclusion (P2M readings, Phase 3 verdicts and predictions) is ROBUST if both accepted models give the same direction/verdict; if they
disagree it is reported as dependent on the unknown 3D background connectivity. If only one model is accepted, its conclusions are
reported with that caveat. Neither model is chosen because it gives the more favourable answer.
