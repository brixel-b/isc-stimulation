# wsens: model window features under the drained edge (29 Dec 2026) — pre-registration (sensitivity)

Requested by Bernard (12:44, "Ok"), after bnd_checks_v1 check 1 (model curves differ between the drained and the closed edge inside the
registered fit windows: p95 |dlog dp| 0.62 > 0.02; mostly INJ1-1 before and INJ2-4 windows reaching t*). Written and committed before any
wsens output. Tag `wsens-prereg-20261229` before running (Bernard; may follow), `wsens-results-20261229` after.

## What is rerun
- The per-pair model features of scen_v28 (windows_lib onset; ON-test onset ton_on; Theis logT/logS and Barker n in the registered field
  windows, out/windows/pairs.csv) for the states pre', G2, K9o2, GK9o2m, GK9o2 of out/scen_gk9_v28 (apertures and storage unchanged),
  9 field-like networks, all pairs of p2n_core.Model, field rates, time grid fw.grid(1 s, t*, 12), TR-BDF2, SITE_DX 0.25; only change:
  every node on the 160 m domain edge held at dp = 0 (drained edge, bnd1). QC: transient_qc gated for INJ1-1, INJ1-4, INJ2-4, PRP1-2
  (as scen_v28). Code: scen_feat_v29d.py (the run() of scen_v28 copied unchanged, states read from seg_<seed>.npz) -> out/scen_gk9_v29d.
- The registered summaries on these features, code unchanged except the input folder and output names: gk9c_summary_v2.py (gk9c readings:
  dT, dD, dDapp CONSISTENT / TOO SMALL / TOO LARGE against the 9-network 10-90 % range; local-gain contribution) and xh_transient_v4.py
  (per-pair Spearman rho, sign agreement, medians). Field values unchanged.

## Readings (fixed)
- Primary: for GK9o2m (and G2 as before), each gk9c reading under the drained edge is compared with the closed-edge reading
  (gk9c_summary_v1.json). ROBUST if every reading is the same; otherwise CHANGED, listing which readings changed and in which direction.
- Secondary (reported): pooled model medians of dT, dS, dD, onset change under both edges; xh_transient per-pair rho for dT, dD and onset.
- If CHANGED: the closed-edge readings are not withdrawn (they are the registered analysis); the paper reports both, with the drained edge
  as the physically preferred late-time boundary, and the modelling document states which readings depend on the boundary.
