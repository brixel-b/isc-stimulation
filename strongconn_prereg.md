# Pre-registration: can one strong new connection slow other cross-hole responses? (strongconn)

Written 28 Dec 2026, before any run. To be approved by Bernard and tagged `strongconn-prereg-20261228` before running.
Descriptive context: running log 28 Dec ~12:40 and ~13:30 (onset_robust_v1, xh_drain_closure_v2).

## Question
In the field, the post-stimulation constant-rate test from INJ2-4 (same rate, 666.7 mL/min) shows pressures at 1200 s about 10×
higher at INJ1-1 and INJ1-2 (+1.17 and +1.13 log), and lower at PRP1-2 (−0.33 log), with a slower onset at PRP1-2 (−0.47 log;
robust to thresholds and repeated on 13 and 16 Mar). The GK9o model gives +0.17, +0.06, −0.04 and −0.04.
Purpose: test whether **opening alone** — one strong new connection from INJ2-4 towards INJ1 — can divert enough of the fixed
injected rate to slow the response at PRP1-2 and lower pressures elsewhere, as the field shows.

## Model
- Networks: the 9 field-like networks of E1 (27, 59, 87, 194, 199, 202, 218, 231, 247); apertures and storage of pre′ and GK9o
  from `out/scen_v27_store` (identical to `out/scen_gk9_v26`).
- Strong connection ("channel"): the widest path (maximum-bottleneck path in log T, boreholes as conduits, as in `xh_flowpaths_v1`)
  in the GK9o network from the INJ2-4 interval node to the INJ1-2 interval node, and likewise to INJ1-1. On the union of the two
  paths, every non-borehole segment with aperture below b_c is raised to b_c; storage of a changed segment is scaled with the
  water-storage term b·c_w only (fracture compressibility unchanged). Nothing else changes.
- Levels: b_c ∈ {60, 100, 150, 250, 400} µm (GK9o bridge opening is 46 µm on top of the pre′ aperture).
- Tests: closed edge, field rates of each campaign, TR-BDF2 on fw.grid(1, t*, 12), as in `xh_drain_closure_v2`.
  Sources: INJ2-4 (13 field pairs), PRP1-2 (reverse direction), INJ1-4 and INJ1-1 (side effects).
- Metrics per pair, as `xh_drain_closure_v2`: onset (first t with dp/q > θ of `out/onset/pairs.csv`, interpolated in log t),
  dp/q at 1200 s, A = mean dp/q over t ≥ 0.9 t*; changes are relative to pre′. Also reported: share of the injected rate leaving
  INJ2-4 through the channel at 1200 s, channel length and number of segments changed.

## Calibration (one parameter, fixed rule)
For each network, b_c is chosen from the five levels as the one whose mean dlog(dp at 1200 s) at INJ1-1 and INJ1-2 (INJ2-4 source)
is closest to the field mean, +1.15. This uses only the INJ1-1 and INJ1-2 amplitudes. Everything below is a prediction.

## Outcomes (at the calibrated level)
- Primary: INJ2-4→PRP1-2 onset change, median over the 9 networks.
  - **Supported** ("opening alone can produce the slowdown"): median ≤ −0.24 (half the field value) and at least 5 of 9 networks ≤ −0.10.
  - **Partly**: median between −0.24 and −0.10.
  - **Not supported**: median > −0.10.
- Secondary (reported, no decision rule):
  1. dp change at 1200 s at PRP1-2 (field −0.33) and INJ2-1 (field −0.41).
  2. Over the 13 INJ2-4 pairs: Spearman ρ, sign agreement and RMS against the field for onset and for dp at 1200 s, vs GK9o.
  3. Reverse PRP1-2→INJ2-4 (field +0.18): expected to stay close to the forward value because the model is linear and reciprocal;
     reported to make that explicit.
  4. Side effects: for the INJ1-4 and INJ1-1 sources, ρ / sign / RMS of onset changes against the field, vs GK9o. A level that
     matches INJ2-4 but worsens these (ρ down by more than 0.2) is reported as such.
  5. All five levels shown, not only the calibrated one, so the dependence on b_c is visible.
  6. Held-out check (added 28 Dec before tagging, Bernard 12:41): INJ1-5 is not used in the calibration; its dp change at 1200 s
     (field +0.41) and onset change (field +0.66) are reported as an independent prediction.
- Plausibility check (reported): the channel's share of the INJ2-4 rate and the implied transmissivity of the channel, compared with
  the largest post-stimulation interval transmissivities.

## What would change the reading
- If even b_c = 400 µm cannot raise INJ1-1/INJ1-2 by +1.15, the calibration is reported as failed and the primary outcome is
  evaluated at 400 µm, labelled "under-calibrated".
- Any deviation from this plan is logged as an amendment before use.

## Files
Scripts: `dfnhm/examples/field_analysis/windows/strongconn_v1.py` (per network), `strongconn_summary_v1.py`.
Outputs: `dfnhm/examples/out/strongconn_v1/`. Frozen with `chattr +i` and a SHA-256 manifest; results tag `strongconn-results-DATE`.
