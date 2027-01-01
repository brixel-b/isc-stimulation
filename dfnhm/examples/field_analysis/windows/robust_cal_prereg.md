# Robustness of the headline model results across calibrations on pre′ — registration (1 Jan 2027)

Approved by Bernard, 1 Jan 2027 (plan "Robustness of the headline model results across calibrations on pre′", 23:09; R3 revised 23:20).
Registered while stage 2 of the recalibration (p2npp) runs on the server and before its result is known. Tag robustcal-prereg-20270101
(Bernard, laptop) before the run; robustcal-results-<date> after.

## Why
Stage 1 of the recalibration on pre′ moved the best calibration (+3.0 / H 20 → +3.5 / H 20, line source). Instead of rebuilding everything
at one new calibration, this test asks whether the headline model conclusions on v16u9 change with the calibration.

## What is run
scen_v30.py (= scen_v29.py with the calibration as argument; reproduction at C0 checked on network 27 before registration, check_scen_v30.py:
REPRODUCED, all npz arrays and all state records identical, out/robust_cal_check_v1/check_27.json) for
the 9 field-like networks (27, 59, 87, 194, 199, 202, 218, 231, 247) at each calibration below: pre′, G2, K9o2, GK9o2m, GK9o2 states, QC,
features, exactly as v16u9. Same networks at every calibration; field-like selection is not redone.

## Calibrations (by rule, robust_cal_select_v1.py, from the stage-2 outputs)
- C0: +3.0 / H 20 / line 1 (reference; must reproduce out/scen_gk9_v29_link in all 9 networks, integers and strings exactly and numbers
  within 1e-6 relative (another machine; the stage-2 gate found 3.4e-8), else the test is invalid).
- C1: the stage-2 choice (2a_choice.json); dropped if it equals C0.
- C2: the best eligible stage-2 combination (no negative storage) whose H differs from C1's (from C0's if C1 is dropped); ties as registered.

## Readings and criteria (robust_cal_summary_v1.py; readings code copied from gk9c_summary_v3.py, checked to reproduce it on v16u9)
Per calibration, for G2, K9o2, GK9o2m: per-network medians of dlog T, dlog D, onset dlog D_app; reading CONSISTENT / TOO SMALL / TOO LARGE
(field value against the 10–90 % range of the 9 networks); local-gain contribution GK9o2m − K9o2 "added" if |median paired difference|
> 0.03 log and ≥ 8 of 9 networks share its sign.
- R1: every reading is the same at all calibrations.
- R2: median over networks of G2 dlog T / 0.18 lies in [0.3, 0.7] at all calibrations.
- R3: at every calibration the same as at C0: (K9o2 median dlog D > G2 median dlog D) and the "added" flags for dlog T, dlog D, dlog D_app.
- Verdict: ROBUST if R1–R3 hold, else NOT ROBUST naming the failing criteria. Valid only if all state QC passed and C0 reproduces v29.

## Already known at registration (disclosed)
C0 on v16u9 (gk9c_summary_v3, 30 Dec): all nine readings TOO SMALL; G2 dlog T 0.074 (ratio 0.41); K9o2 dlog D 0.139 > G2 0.079;
local contribution added for dlog T (GK9o2m 0.137 vs K9o2 0.064), not for dlog D or D_app. R3 was first written as "not added at every
calibration" (true on v16u8, gk9c v1); it would have failed at C0 by construction and was revised to "same as at C0" before registration.
Stage-1 window values (out/p2n_pp_v16u9_s1) are known; stage-2 values are not.

## Run
On the server after stage 2: REPRODUCE_robust_cal.md. Outputs out/robust_cal_v1/ (calibrations.json, s<shift>_H<H>_L<line>/v16u8/,
summary.json), tarball back, extract_results.py, frozen with a manifest. Nothing after the run changes a calibration, reading or criterion.
