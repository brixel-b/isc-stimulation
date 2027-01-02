# Are the cross-hole changes near-well or inter-well? Field and model by pair class. Pre-registration (DRAFT for Bernard's approval, 2 Jan 2027)

Status: draft, not approved, nothing computed by class yet except what is disclosed below. Tag pairclass-prereg-<date> after approval.

## Why
check_hs2_v1 / check_hs2_ceff_v1 (2 Jan, descriptive) showed that in the model the fitted cross-hole T can rise with no change in
steady pair conductance, when a stimulated interval or its same-borehole neighbour is in or next to the pair. The field cross-hole T is
fitted in the same way. Question: do the field changes, and the model changes, sit in pairs that contain or neighbour a stimulated
interval (near-well), or also in pairs that do not (inter-well)?

## Pair classes (fixed from the geometry, before any class summary)
Stimulated intervals: INJ1-1 (HS2), INJ1-2 (HS3), INJ1-3 (HS5), INJ1-4 (HS4), INJ1-5 (HS8), INJ2-1 (HS1).
- A: source or observation interval is a stimulated interval.
- B: not A; source or observation interval is next to a stimulated interval in the same borehole (interval number +-1): INJ2-2 only.
- C: neither (inter-well pairs).

## Data
Field (frozen):
1. Curve shifting, primary field measure (F7/F9): out/cs/pairs_main.csv, the 19 usable pairs from 4 sources (dlogT, dlogS, dlogD).
   DISCLOSED: the per-pair values were printed on 2 Jan at about 09:15 while checking this file (and were in the December results):
   the 6 class-C pairs (INJ2-4 to PRP1-2, PRP2-2, PRP1-3, INJ2-3, INJ2-5; PRP1-3 to INJ2-5) all have dlogT > 0 (0.15-0.39).
   The curve-shift part of this test is therefore descriptive.
2. Theis in boundary-free windows (the estimator the model readings use): dfnhm/examples/out/windows/pairs.csv, pairs fitted within the
   cut-offs in both epochs (25). Not yet looked at by class.
3. Onsets: dfnhm/examples/out/onset/pairs.csv, pairs with a finite dlog_ton (54 rows). Not yet looked at by class.
Model (frozen, v16u10 = v16u9 at C1): final states G2, K9o2, GK9o2m (out/robust_cal_v1/s+3.5_H20_L1), 9 networks; per pair the change
from pre of fitted logT, logS and onset, as robust_cal_summary_v1.readings. Not yet looked at by class. Also, per class-C pair, the
change in steady two-point conductance (dfnhm.steady, gated as in check_hs2_ceff_v1) for G2, K9o2 and GK9o2m.

## Readings (decided now)
For each data set and class: n pairs, n sources, median change, share of pairs with the change > 0 (< 0 for S), and a 95 % interval by
bootstrap over sources (resample sources with replacement, all their pairs; 10,000 draws, seed 20270102).
- Field reading (Theis windows, primary for this test; curve shifting reported beside it as descriptive):
  cross-hole T counts as INTER-WELL EVIDENCE if class C has median dlogT > 0 with the 95 % interval above 0 and >= 75 % of its pairs up;
  NEAR-WELL ONLY if class C median <= 0 or its interval includes 0 while class A's is above 0; otherwise UNDETERMINED (too few pairs).
  The same rule for onsets (dlog D_app). Storativity is reported, not read (F9: not established).
- Model reading, per state, over the 9 networks (network medians per class, then median over networks): whether class C shows a
  fitted dlogT > 0.02 and whether its steady conductance change is > 0.02 log units. A fitted gain without a conductance gain is read as
  an estimator (near-well / transient) effect.
- Comparison: the field and model class-C values side by side; no threshold.

## Reporting
Classes with fewer than 4 pairs or 2 sources are reported as counts only. Anything beyond this list is descriptive.
Outputs: out/pairclass_v1/{field.csv, model.csv, summary.json}, frozen with a manifest. Script pairclass_v1.py, committed before running.
