# wincheck — pre-registration (30 Dec 2026, 01:10)

Do the registered field fit windows (windows-prereg-20261222) give different Theis T and S once the part of each window that the model's
boundary choice affects is removed? Written and committed before any refit. Bernard tags `wincheck-prereg-20261230` later. Post hoc
work is descriptive; amendments are logged before use.

## Already seen
fig_bnd_windows_v1..v4 (30 Dec, commit 60653b99): the share of each window after t_b (model closed vs drained edge differ by > 0.02 log)
is large for INJ1-1 before (median 52 %) and INJ2-4 before (13 %), small elsewhere. No refit has been done.

## Inputs
- Records: the amendment-1 raw tree used by windows.py, rebuilt in a scratch folder from the repository: isc_in/src/data/pre_cri/preCri/
  01_raw files with the three records of isc_in/src/data/pre_cri_amend1 (PRP2-2, INJ1-1, PRP1-1) in place, and isc_in/src/data/post_cri/
  postCri/01_raw files. (The late-start correction pre_cri_corr_v1 is NOT applied: this check isolates the window length.)
- Pairs, rates, t*, noise, classes: out/fld3_a1/pairs.csv; processing and fits: windows_lib.process and windows_lib.fit (exact copies of
  windows.py), distance r as windows.py.
- t_b per window: out/bnd_windows_fig_v1.csv (median over the 9 field-like networks; pre' before, GK9o2m after).
- Units: the 63 usable windows of the sources INJ1-1, INJ1-4, INJ2-4 (before and after) in that table.

## Reproduction gate
Refitting each window over its registered [t_on, t_end] must reproduce out/windows/pairs.csv logT and logS within 1e-6 for every
window with a Theis fit. If any fails, the run stops and the cause is logged as an amendment before rerunning.

## Measures
- Truncated window [t_on, min(t_end, t_b)]. Refitted with the Theis model (windows_lib.fit, n = 2) if it spans >= 0.5 log units and holds
  >= 8 samples (the registered usability rule); otherwise NOT REFITTABLE (reported). Windows with t_b >= t_end are unchanged (shift 0).
- dlogT = logT(truncated) - logT(registered), dlogS likewise; whether the fit still counts (RMS cut-offs 0.1 / 0.2) is reported.
- For pairs refittable in both epochs: shift of the pre/post change, d(logT_post - logT_pre) and d(logS_post - logS_pre).

## Readings
- Per source x epoch group with >= 3 refitted windows: MATERIAL if the median |dlogT| or the median |dlogS| exceeds 0.1; else MINOR.
- RECALIBRATION WARRANTED if any before-stimulation group (the calibration targets) is MATERIAL, or if for any source the median shift
  of the pre/post change in logT or logS exceeds 0.1 in absolute value; otherwise NOT WARRANTED. Whether to recalibrate stays Bernard's
  decision.

## Caveats stated before running
t_b is a model quantity (where the model's edge choice matters), not a field boundary; the check measures the sensitivity of the field
fits to window length, not which edge is right. Shorter windows fit less of the curve, so T and S can shift for reasons other than the
boundary; the comparison is therefore read together with the model's own shift (closed vs drained) in the same windows.

## Outputs
windows/wincheck.py -> out/wincheck/ (windows.csv, summary.json); frozen with a manifest; results tag by Bernard.
