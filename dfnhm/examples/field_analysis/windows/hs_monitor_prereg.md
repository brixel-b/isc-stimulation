# Monitoring-interval responses during the six stimulations — rules (written before looking at any monitoring trace)

30 Dec 2026, 23:30. Bernard (23:15-23:16): "check which interval in the PRP boreholes responded and compare this with the simulated
post-stimulation cross-hole responses to get an idea of how the connectivity evolved" — "yes". **DESCRIPTIVE**: no test, no p-value.

## Inputs (Bernard's stimulation archives, uploaded 30 Dec; extracted unchanged into new folders outside the repository, path given by
environment variable HS_RAW; SHA-256 first 12 hex of each input)
| HS | date | injection protocol .dat | Pressure_Monitoring .mat |
|---|---|---|---|
| HS2 | 2017-02-08 | 665451be2468 | dbb9513699ee |
| HS4 | 2017-02-09 | fbb35b5fdb70 | ad1c8969ec35 |
| HS5 | 2017-02-10 | b7c1ead1c682 | 80318b68eb68 |
| HS3 | 2017-02-13 | 3080d577d437 | 743b9ee071f9 |
| HS8 | 2017-02-14 | 92d826bc62b4 | d5de14051763 |
| HS1 | 2017-02-15 | 24c7404ff555 | 10839d79a1b1 |
Monitoring channels (Data struct, kPa, 20 Hz): PRP1_1, PRP1_2, PRP1_3, PRP2_1, PRP2_2, PRP3_1, PRP3_2, SBH4_1. The passive INJ interval
(pressure_obs) is reported only descriptively (its interval id is not mapped here).

## Rules
1. Time base: monitoring averaged in 10 s bins. Injection start t0 = first time the injection pressure (.dat, MPa) reaches 0.3 MPa.
   Window = t0 to the end of the injection record.
2. Baseline: the 15 min before t0. Linear trend fitted to the 10 s bins; sigma = SD of the residuals. Deviation r(t) = p(t) - trend(t).
3. Threshold = max(5 sigma, 2 kPa). Response = |r| >= threshold in at least 3 consecutive bins (30 s) inside the window.
   Onset = first bin of the first such run. Peak = r at max |r| in the window; sign = sign of the peak.
4. Class: NONE (no response); HYDRAULIC = positive peak and not step-like; DEFORMATION-LIKE = negative peak, or step-like
   (r one bin after onset >= 50 % of r 30 bins after onset, i.e. most of the rise within 10-20 s). Reported: onset delay after t0
   (min), injection pressure at onset (MPa), peak (kPa), peak / maximum injection pressure.
5. Field comparison (field only): for the pair stimulated interval -> monitoring interval, the class of the same pair in the January
   (pre) and March 2017 (post) repeat cross-hole tests (out/windows/pairs.csv pre_class, post_class). Categories: responded during the
   stimulation AND in March; during only; March only; neither; pairs with ND reported apart.
6. Model comparison: networks 27, 199, 218, 247 of the v16u9 step states (out/scen_gk9_v29_seq): model 'resp' of the same pair in the
   state just before the stimulation (pre' or the previous step) and just after it. HS1 (INJ2-1 is not a field cross-hole source,
   so the model records have no INJ2-1 pairs): not compared.
7. Outputs out/hs_monitor_v1/ (responses.csv, comparison.csv, summary.json), figure fig_hs_monitor_v1. Any rule changed after
   seeing a trace is logged as an amendment before use; anything decided after seeing results is labelled descriptive.

## Caveats stated in advance
Responses during stimulation occur at injection pressures near or above jacking: they show connectivity with fractures held open,
not residual connectivity. Pressure changes from deformation can be positive and delayed too; the class is a screen, not a proof.
Tunnel and long-term drifts are only removed linearly from a 15 min baseline.
