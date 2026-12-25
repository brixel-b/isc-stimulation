# Step-wise reconstruction on the E1 field-like networks (25 Dec 2026, descriptive; Bernard 09:46)

Written before running. Networks: the 8 field-like networks of ensemble E1 (seeds 59, 87, 194, 199, 202, 218, 231, 247; out/scen_e1_v24/summary_e1.json).

States: scen_v20.py with K9_BUDGET=5 (as E1), pre (= pre', sealed fractures closed) and the cumulative K9o states in field order
HS2, HS4, HS5, HS3, HS8, HS1: after each stimulation, the K9o bridges of that stimulation and all earlier ones (bridge assigned to the
stimulation that placed it, i.e. model placement); the last state is the full K9o. A stimulation without a bridge leaves the state unchanged.
State lists per seed: `K9o:HS2,...,K9o` as in seq_e1_scen.txt (from the E1 bridge table). Check: the K9o state must reproduce the E1 record
of the same seed (same bridges and per-pair values).

Summary per step (pooled over the 8 networks, as ensemble_e1_summary.py): median of per-pair dlog T, dlog S, dlog D = dlog T - dlog S
(Theis fits in both states) and dlog D_app from onsets (pairs with field onsets in both states), relative to pre; 95 % interval by bootstrap
over networks and, within each, over sources (2,000 draws, numpy seed 20261225 + step index). Figure fig_seq_e1_dates_v1: layout of
fig_seq27_dates_v3 (date axis, broken), pooled median with error bars per step, network 27 (model placement) as a thin grey reference line,
field after all six.

Output: out/scen_seq_e1_v20/v16u8/r<seed>.json (frozen, manifest), out/seq_e1_summary_v1.json.
