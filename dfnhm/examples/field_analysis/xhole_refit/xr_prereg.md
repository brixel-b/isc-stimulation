# XR: refit of the 36 paired cross-hole records with derivative-based common windows (APPROVED, 21 Dec 2026)

Status: APPROVED by Bernard 21 Dec 2026 11:23 ("ok"), unchanged from the draft. Nothing fitted before this tag. Tagged
`xr-prereg-20261221`; results are tagged `xr-results-<date>`. The 36 pairs, their v12 fits and the XST statistics have already been seen,
so the analysis is post hoc in that sense; this plan fixes every choice before any new fit is made.

## Why
The v12 Theis fits behind the before/after T, S, D and t_c (data/cri_paired_D_v12.csv) use different windows in the two campaigns
(e.g. INJ2-4 pairs to ~33 500 s before, ~18 900 s after) and run past the peak of the pressure derivative, where a constant-head
boundary or leakage makes the infinite-acting Theis model invalid (fig_xhole_fits36_v1). The script that produced those fits is not in
the repository. An earlier common-window refit (out/field_window_check) used the overlap of the v12 windows, still past the peak, and
failed its own validation. XR fits the raw records again, with windows set by the derivative and identical in both campaigns.

## Data
- Pairs: the 36 rows of data/cri_paired_D_v12.csv (source, obs, r, pre_test, post_test, Qpre, Qpost). No pair is added or removed here.
- Records: isc_in/src/data/pre_cri/preCri/01_raw files and post_cri/postCri/01_raw files, files cri_<source>_{inj,mon}[_<letter>]_bu.txt
  (post letter from post_test), 1 Hz, e_time in s from injection start, pressure change in kPa. Used as recorded: no baseline or drift
  correction (Bernard, Dec 2026: raw records are the data of record).
- Rates: Qpre, Qpost from the table (mL/min). Each record is divided by its own rate before fitting.

## Processing (fixed before any fit)
1. Noise: sigma = 1.4826 x MAD of the residual from a centred 300 s running median over the whole record; q = smallest step between
   distinct values (as FLD3).
2. Log resampling: bins 10 per decade from 1 s to the record end; value = median of the 1 Hz samples in the bin; bins with < 3 samples
   dropped.
3. Derivative: Bourdet derivative dp/dln t on the binned record with smoothing window L = 0.2 log cycles.
4. Start of a campaign window, ts_c: first bin from which dp > 5 sigma + q holds for three consecutive bins, and not before 10 s.
5. End of a campaign window, te_c: the time of the derivative maximum if the derivative later falls below 0.8 x that maximum within the
   record (peak, then decline: boundary or leakage); otherwise the record end.
6. Common window: [max(ts_pre, ts_post), min(te_pre, te_post)], applied to both campaigns.
7. Admissible pair: common window >= 0.5 log cycle and >= 6 bins in each campaign. Otherwise the pair is EXCLUDED and listed with the
   reason; it is not refitted with another window.

## Fit
- Theis (radial, n = 2): dp/Q = C E1(t_c / t), free C and t_c, least squares on log10(dp) over the window bins (bounded,
  log-parameterised). Units and conventions as dfnhm/dfnhm/analysis.py fit_theis: T = Q rho g / (4 pi C) with Q in m3/s and dp in Pa,
  rho g = 9810 Pa/m; D = r^2 / (4 t_c); S = T / D.
- Uncertainty: 95 % interval of log10 T and log10 t_c from the Jacobian at the optimum.
- Quality per fit: A if log10 RMSE <= 0.05 and window >= 1 log cycle; B if log10 RMSE <= 0.10 and window >= 0.5 log cycle; else C.
  Usable pair: A or B in both campaigns.
- Reproduction check (before any comparison): the same code with the v12 windows (ts/te columns of the table) must reproduce the v12
  T0, T1 within 0.05 log10 for at least 20 of the 23 v12-usable pairs. If it does not, stop and report; nothing else is run.

## Statistics (as XST, unchanged)
On usable pairs: d = log10(after) - log10(before) for T, S, D, t_c; mixed model d ~ 1 + (1 | source), REML, Kenward-Roger df (xst.R
logic); Wilcoxon signed-rank with Hodges-Lehmann; source-level sign-flip (exact); Holm across T and S.
Readings: T (or S) CHANGE SUPPORTED if the Holm-adjusted mixed-model p < 0.05, otherwise NOT ESTABLISHED. D and t_c are reported as
supporting (they are not independent of T and S).

## Pre-specified sensitivities (reported beside the main result; no reading attached)
- S1: window end at 0.8 x the derivative-peak time.
- S2: decline threshold 0.5 instead of 0.8 (the rule of analysis.py _valid_window).
- S3: usable = quality A only.
- S4: per-campaign windows (ts_c, te_c) instead of the common window.

## Outputs
out/xr/{fits.csv, pairs.csv, result.json, run.log}, figure fig_xr_fits36_v1 (all 36 pairs: data, derivative, both windows, fits),
frozen (chattr +i, SHA-256 manifest), comparison with v12 values as a descriptive table.

## What is not done
- No manual window choices. If the check figure shows an automatic window that looks wrong, it is reported, not changed; any change
  needs Bernard's approval and is labelled post hoc.
- No other models (no leakage or boundary model) in this step.
- The DFN models are not rerun; rescoring them against the new field values is a separate step.

## Amendment 1 (21 Dec 2026, approved by Bernard 11:28, before any main fit)
The reproduction gate against the stored v12 values failed (11/23) because those values cannot be reproduced from the repository
(xr_gate_report.md). The gate is replaced by an implementation check: the XR fit applied to the v12 binned records with the window that
dfnhm/dfnhm/analysis.py fit_theis actually uses must reproduce fit_theis's T within 0.01 log10 in at least 44 of the 46 campaign fits of
the 23 v12-usable pairs. That the v12 values are not reproducible is recorded as a finding. Everything else is unchanged.
