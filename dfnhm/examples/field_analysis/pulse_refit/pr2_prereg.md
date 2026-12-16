# PR-2 — compliance-aware refit of all pulse tests: pre-registration (16 Dec 2026)

Requested by Bernard 16 Dec 15:31 ("redo also a fit that takes into account changes in compliance and redo the comparison").
Choice (question card, 16 Dec): Δp0 = logged pulse pressure (P_max − P_ini). Follows PR (tag pr-results-20261216). Nothing fitted
before tag pr2-prereg-20261216.

## Per-test quantities
- Compliance C = ΔV / Δp0 [m³/Pa]; ΔV = shut-in (injected) volume, Δp0 = logged pulse.
- Record normalised by the logged pulse: y(t) = Δp_record(t) / Δp0 (a pulse that decayed before the first sample starts below 1).
- Fit as PR: Cooper–Bredehoeft–Papadopulos F(α, t/τ), α grid 1e−10…1e−1 (half decades), τ optimised; window t > 0 until y < 0.02.
- T = C ρ g / (π τ), ρ = 1000 kg/m³, g = 9.81 m/s².

## Metadata sources and matching rules
- Pre: pt_parameters_rev2.xlsx, sheet preHS_pt, row pt_<int>_<n>: ΔV = column 3 (m³), Δp0 = column 10 (kPa). Record ↔ row by the
  same test number n (records as in PR). Missing ΔV or Δp0 → no compliance → excluded.
- Post: posths_pt_summary.txt (original). Its rows are realigned to tests by matching (p_ini, p_max) to the post inventory PT rows
  (|difference| ≤ 1 kPa on both; unique match required). Inventory tests are mapped to decay records (_dp input/<int>/pt_<int>_<x>)
  by date order within each interval, only where the interval's matched-test count equals its record count; otherwise unmapped.
  ΔV = shut_in_v of the realigned row, Δp0 = its dp.
- Consistency flag META_MISMATCH: first recorded Δp > 1.3 × Δp0 (a record cannot exceed its own pulse → record and metadata are not
  the same test). Such tests are excluded from the primary result and listed.

## Outputs (descriptive)
- Per test: ΔV, Δp0, C, α, τ, T, R², flags (as PR plus META_MISMATCH, UNMAPPED).
- Per interval: median log T pre and post (included tests), Δlog T_C; compared with (i) the original Δlog k (aperture_all_intervals.csv),
  (ii) PR equal-compliance Δlog T, (iii) the log C change pre → post (median per interval).
- Validation: pre log T here vs the original pre fits (same method, should agree where metadata match).
- Re-computed descriptive correlations at unstimulated intervals (|Δ| vs distance, vs stimulation pressure) and Δ vs log k0 for the
  stimulated intervals, for all three versions.
