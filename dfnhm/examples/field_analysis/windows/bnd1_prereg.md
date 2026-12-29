# bnd1: does a drained (fixed-head) outer boundary reproduce the field's late-time levelling? (29 Dec 2026) — pre-registration

Requested by Bernard (12:10, "Lets do 2 first"). Written and committed before any bnd1 output. Tag `bnd1-prereg-20261229` (Bernard,
from his laptop) before running; `bnd1-results-20261229` after.

## Why
fig_xh_dp_fieldmodel_v1 / fig_xh_dpq_fieldmodel_v2 (29 Dec, descriptive): with the closed 160 m edge of the model of record, the
simulated monitoring dp keeps rising at late time while the field levels off; at late time the model is up to about x10 too high
(INJ2-4, 2.6-day test). The fitted features used so far come from boundary-free early windows (windows_prereg.md), so this was not
tested. The ISC rock volume is bounded by drained tunnels, so a fixed-head boundary is physically plausible. The closed edge was
chosen on 23 Dec (descriptive edge tests); this test asks only whether the late-time behaviour, not the calibration, depends on it.

## Design (fixed)
- Networks: the 9 field-like networks (27, 59, 87, 194, 199, 202, 218, 231, 247). Sources: INJ1-1, INJ1-4, INJ2-4 (the three long,
  strong cross-hole tests). States: pre' and GK9o2m of out/scen_gk9_v28 (segment apertures and storage unchanged).
- Boundary variants:
  - A (reference, closed edge): the existing curves out/xh_curves_v1 (same states, rates, time grid and solver).
  - B (drained edge): identical, except that every node on the 160 m domain edge is held at dp = 0 (Dirichlet; LinearTransient
    with net.outer_nodes = the edge nodes, as fig_reroute27_v1 and seis3 part 2 do for steady solves). No other change: no
    recalibration, same step-A shift, same storage.
- Solver and QC: as xh_curves_v1 (TR-BDF2, SITE_DX 0.25, grid fw.grid(1 s, t*, 12 per decade), field rates); dfnhm.qc.transient_qc
  for every source and state with the drained nodes counted as outflow, gated with dfnhm.qc.gate; stored under 'qc'.
- Field records: monitoring channels of the raw cross-hole files (the injection channels are not used; see inj_start_check_v1),
  FLD3 pairing and rates; 31 s running median. Pairs: source x monitor with FLD3 3-sigma class 'both' (responding before and after),
  evaluated in each epoch separately (before: field pre vs model pre'; after: field post vs model GK9o2m).

## Metrics
- M1 (primary), late-time slope: least-squares slope of log10 dp on log10 t over the late window [max(10 t_on, t*/10), t*], where
  t_on is the field ON-test onset of that pair and epoch (out/onset/pairs.csv) and t* the field record length; the same window for
  the model curve. Pairs whose late window spans less than 0.5 decade, or whose field dp is below 3 noise sigma (FLD3 sigma) at t*/10,
  are excluded. Model value per pair = median over the 9 networks (pairs with < 5 networks giving dp > 0 in the window excluded).
  Statistic: median over pairs of |s_model - s_field|, per variant and epoch.
- M2 (secondary), late-time amplitude: |log10(dp_model / dp_field)| at t* (dp/Q both), median over pairs, per variant and epoch.
- M3 (check), early time unchanged: ON-test onset recomputed on the model curves of A and B (scen_v28 on_onset rule and per-pair
  threshold); median over pairs of |log10(t_on,B / t_on,A)| per epoch; and the pre->post onset change (model, median over pairs)
  under A and B.

## Readings (fixed)
- M1, per epoch: DRAINED EDGE REPRODUCES THE LATE-TIME LEVELLING if the median |s_model - s_field| under B is <= 0.15 AND the
  per-network median |s_model - s_field| is smaller under B than under A in >= 7/9 networks; NO IMPROVEMENT if it is smaller under B
  in <= 2/9 networks; otherwise PARTIAL. The overall reading is the weaker of the two epochs.
- M2: reported (median |log ratio| under A and B); IMPROVED if B is lower by >= 0.3 log units, else NOT IMPROVED.
- M3: EARLY TIME UNCHANGED if the median |log10(t_on,B / t_on,A)| <= 0.05 in both epochs; otherwise EARLY TIME AFFECTED, and the
  onset-based model-field comparisons (xh_transient_v3, fig_onset_fieldmodel_v1) are flagged for a rerun under B.
- What follows either way: if B reproduces the levelling and M3 is unchanged, the drained edge is adopted for late-time and amplitude
  comparisons only (the registered early-window features stay as they are); if not, the late-time mismatch is reported as a known
  model limitation. Either reading is stated in the modelling document.

## Outputs (new folders, never overwritten)
out/bnd1/ (curves c<seed>.npz and qc_<seed>.json for variant B; pairs.csv with M1-M3 per pair; summary.json); script
field_analysis/windows/bnd1.py; manifest MANIFEST_bnd1_<date>.sha256. A figure (field vs A vs B for the three sources, dp/Q) is
descriptive and drawn after the summary.
