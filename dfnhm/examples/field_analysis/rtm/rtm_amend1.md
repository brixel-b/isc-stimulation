# rtm amendment 1 — new inputs (28 Dec 2026)

Amends rtm_prereg.md (tag rtm-prereg-20261228). Written before the amended test is run; approved by Bernard
("i'd say we now use your own results", 28 Dec 2026 01:30).

## Reason
The pulse tests of both campaigns were refitted with one Python CBP/Neuzil implementation (pt_raw_check: fit_pre_pt_v1,
fit_post_pt_all_v4, gains_prepost_v1). This showed that the original inputs mixed analyses (INJ1.P1 post value from a single test
of unknown origin, n1 = 1, se1 = 0.01 placeholder; INJ1.P2/INJ1.P3 T->k conversions with different interval lengths) and that the
reported standard errors were too small. Bernard decided the same-method refits are the values of record.

## What changes
- Data: x_i = logT0, G_i = G, se0_i = se0, se1_i = se1 from dfnhm/examples/out/gains_prepost_v1.csv, selection "all"
  (interval mean over all tests; se = max(scatter s.e., fit-range s.e.)). Same six intervals.
- beta_obs is recomputed from these data (OLS slope; known from gains_prepost_v1: -0.49). This is stated openly: the slope of the
  new inputs was seen before this amendment, so the amended result is reported as an amended test, not as a blind one.

## What does not change
Null model, 100 000 replicates, seed 20261227, error grid (k in {1,2,3,5}; f in {0,0.1,0.2,0.3,0.5,0.75,1.0}), break-even floor f*
(bisection 0-2, tolerance 0.01, p >= 0.05), plausible floor 0.3, decision rules, stated limits.
Note: because the new se already include fit-range uncertainty, f* is now a floor added on top of larger errors.

## Outputs
dfnhm/examples/field_analysis/rtm/rtm_v2.py, dfnhm/examples/out/rtm_v2.json, figures_out/paper/fig_rtm_amend1_v1.png;
tag rtm-amend1-20261228 (before running) and rtm-amend1-results-<date> (after), made by Bernard.
