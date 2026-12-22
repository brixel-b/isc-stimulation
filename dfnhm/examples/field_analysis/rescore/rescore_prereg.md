# Model rescoring against the revised field targets: pre-registration (22 Dec 2026; APPROVED by Bernard 12:04; run after amendment 2, targets = the main results then adopted)

## Purpose
Compare the kinematic reconstruction (Phase 3 final states, frozen models M-B and v15) with the revised cross-hole field targets,
using the same method on model and field records. No model is refitted or changed.

## Field targets (frozen, amendment-1 values; tags amend1-xs-results-20261222, cs-results-20261221)
- T1, CS on the 19 usable pairs (4 sources): mixed-model Δlog T +0.32 and Δlog D +0.52 (with their KR 95 % intervals).
- T2, model-free t50 (XS H2): ratio of apparent diffusivity ×1.39 [CI from XS] over 46 pairs, 8 sources.
- Shape (recorded only, not a target; Bernard 22 Dec 12:03): field has one clear shape change among the 22 determinable CS pairs
  (INJ2-4 → INJ1-5, misfit 0.176) and two borderline (0.10-0.12).
- Interval T (pulse refit) is not rescored here: Phase 3 test (iii) stands as reported.

## Model records
- Models and networks: M-B (10 accepted networks) and v15 (8), as Phase 3. Variant A primary, variant B secondary (as Phase 3).
- For every field pair used in T1-T3: simulate the pre-stimulation state and the final state after HS1 (full sequence), source at the
  field rates (Qpre, Qpost) over the field record length of that pair, receivers at the field intervals, 1 Hz, with the Phase 3
  code paths (as pairs_sim.py). New script only; p3_model.py and dfnhm unchanged. Primary: noise-free records. Secondary: each model
  record plus a residual block resampled from the corresponding field record (same blocks as CS), one draw per pair, seed fixed.

## Method on the model records (identical to the field)
- T1: the CS estimator (cs.py, amendments 1 and 2: grid −2..2 step 0.005, Δp/Q plus derivative, overlap ≥ 1 log cycle, shape classes
  0.05 / 0.10). Per network: median Δlog T and Δlog D over the pairs that are usable in BOTH model and field.
- T2: the XS t50 procedure unchanged; per network: median log ratio of D_a over the field pairs of H2.
- Shape (descriptive): per network, number of shape-changed pairs among the 22 field-determinable pairs, and whether INJ2-4 → INJ1-5
  is one of them. No reading, cannot fail the test.

## Readings (per target T1 and T2, per model, per variant)
- CONSISTENT if the field value lies inside the 10-90 % range of the network values; otherwise NOT CONSISTENT, stating whether the
  model is too small or too large. Reported with the model/field ratio of the medians.
- Robust = both models give the same reading (rule A2 of 15 Dec).

## Not blind
The field values are known, and Phase 3 already showed the model diffusivity change to be small (0.06-0.16 log on the old metric).
This test only checks whether that conclusion survives the like-for-like method.

## Run plan
Timing test on one network first; expected about 2 min per network and state, about 1 h in total. Outputs out/rescore/, frozen;
tags rescore-prereg-DATE before running and rescore-results-DATE after.
