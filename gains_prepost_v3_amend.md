# Gains of record, version 3: added post-stimulation pulse tests (amendment logged before any fit)

Written 29 Dec 2026, 02:55, before fitting any of the tests below. Requested by Bernard (29 Dec, 02:47: "fit all the new pulse
tests and update the plots of delta log T1/T0 vs log T0").

**Status: DESCRIPTIVE.** These tests were found after the v2 gains were known, by scanning the continuous INJ logs
(postHS_inj_p.txt, uploaded by Bernard 29 Dec) and matching them to Bronkhorst flow files (isc_in/src/data/bronkhorst_post_summary.csv).
Their decay shapes were seen during the scan (fig_inj1_extra_pulses_v1). v3 is reported beside v2, not in place of it, unless
Bernard decides otherwise.

## Tests added (post-stimulation, March 2017)
| new id | interval | logger rise | Bronkhorst file | V (mL) | dP (kPa) |
|---|---|---|---|---|---|
| pt_inj1p2_n1 | INJ1-2 | 06.03.2017 08:42:34 | 084212 | 45.6 | 196.2 |
| pt_inj1p1_n1 | INJ1-1 | 06.03.2017 09:00:53 | 090018 | 59.4 | 32.6 |
| pt_inj1p1_n2 | INJ1-1 | 10.03.2017 09:02:48 | 090242 | 29.1 | 13.7 |

Not added: INJ1-1 10.03.2017 09:06:23 (no flow file, so no V/dp).

## Fixed choices
1. Record. From postHS_inj_p.txt (1 s sampling): p_ini = median of the 30 s before the rise; the peak is the maximum within 20 s
   of the rise; the record is written in the dp_input format (first row t = 0.1 s at the peak, then t = seconds since the peak;
   columns t, dp = p - p_ini, dp/dp0) and ends at 1200 s or 5 s before the next rise of 3 kPa or more in that interval, whichever is first.
   Gate: the same builder applied to the existing records pt_inj1p1_o, pt_inj1p1_a, pt_inj1p1_b, pt_inj1p2_a, pt_inj1p2_b and
   pt_inj1p2_c must give dp0 within 1 kPa of the existing files. If it fails, nothing is fitted.
2. Volume. V = flow_pct/100 x 666.67 mL/min x inj_dur_s from bronkhorst_post_summary.csv (checked: reproduces Bernard's shut_in_v
   for pt_inj1p1_o, 48.7 vs 48.8 mL, and pt_inj1p2_a, 81.6 vs 81.6 mL).
3. Fit. Same CBP/Neuzil code and settings as fit_post_pt_all_v4 (rw 0.073 m, alpha bounds 1e-12 to 1e2, 41-point profile, 2x misfit
   range), fitted on all points with no deleted points. Sensitivity: the 29-point log-resampled fit.
4. Gains. gains_prepost_v2 rules 1 to 5, unchanged (storage from V/dp; exclusion at search edge, alpha at upper bound, H at 1 s < 0.2;
   measured compliance primary, fixed bracket). Pre-stimulation side unchanged. Identity check: v3 without the added tests must
   reproduce v2 exactly.
5. Constant aperture-increase fit and 95 % band as in fig_gain_t0_v6 (Grimsel mu = 1.2e-3 Pa s). New figure fig_gain_t0_v7 shows v2
   positions of INJ1-1 and INJ1-2 as open circles.
