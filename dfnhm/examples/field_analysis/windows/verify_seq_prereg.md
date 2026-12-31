# verify_seq_prereg (31 Dec 2026): verification of the v16u9 step-by-step reconstruction against the stimulation records, and evolving preferential pathways

Committed before running `verify_seq_v1.py`. Bernard (01:44-01:46): use the dynamic data as a model verification check, not as constraints;
metrics 1, 2, 4, 5 main, 3 and 6 supplementary; threshold 0.002; descriptive; "think of some indicators also as evolving preferential pathways".
Decision logged: the stimulation records are not used to build or tune the steps; they only test them. DESCRIPTIVE throughout.

Model: v16u9 step states out/scen_gk9_v29_seq/v16u8/seg_<seed>.npz, networks 27, 199, 218, 247, settings as seq_flowpaths_v3; steady solves with
steady_refined_v3 (gate unchanged, QC stored). For stimulation k (field order HS2, HS4, HS5, HS3, HS8, HS1) with source s_k: state "before" = state after
the previous step (pre' for HS2), "after" = after step k. Monitoring intervals: PRP1-1, 1-2, 1-3, 2-1, 2-2, 3-1, 3-2, SBH4-1 (those present as wells).

Field: hs_monitor_v4 (checked by Bernard): class per interval; field response ratio r_f = max over injection periods of net rise / (maximum injection
pressure of that period) (0 if no positive net rise). Seismicity: event reach of stimulation k (seis_seq_v16u9_v1 steps.csv: reach_p90, reach_max).
FBG: fault zones straddled by opposite-sign lasting offsets (fbg_allhs_v1 straddles.csv).

## Verification metrics (per network and stimulation)
1. Reached set: model steady pressure ratio r_m = p(interval)/p(source) (radial steady solve, source at +dp, model edge at 0) in "after";
   reached if r_m >= 0.002. Field set = intervals classed HYDRAULIC. Report hits, misses (field yes, model no), false alarms (model yes, field no),
   and the same for "before".
2. Strength ranking: Spearman correlation between r_f and r_m("after") over the monitoring intervals.
3. (supplementary) Change by step k: Spearman between the model log gain log10(r_m after / r_m before) and the field growth = net rise / injection
   pressure in the last responding period minus the same in the first (intervals with >= 2 responding or small periods).
4. Where step k acts vs seismicity: length of segments changed by step k (aperture up by > 1 % or new bridge) by in-plane distance from s_k:
   inside (<= reach_p90), fringe (<= reach_max), beyond; shares of length.
5. Which faults step k changes vs strain: fault zones with >= 0.5 m of changed length in step k, against the zones straddled in fbg_allhs_v1
   (HS5: S3.2, S1.1; HS8: S1.0, S3.1; none for the others): matched / missed / extra.
6. (supplementary) Within-day shut-in decay: not computed in v1 (the forward code gives observation pressures, not the shut-in response of the
   source; only HS2 and HS8 have field values). Listed as not done.

## Evolving preferential pathways (model, per network, source s_k, states before/after; plus the same six indicators from INJ1-3 and INJ2-4 in every state, pre' to after HS1, as fixed references)
P1. Channelling: smallest fraction of live non-borehole segments carrying 80 % of sum |q| L (lower = more channelled).
P2. Where flow goes: shares of sum |q| L on S1 fault zones (S1.0-S1.3), S3 fault zones (S3.1, S3.2) and background fractures.
P3. Bridge use: share of sum |q| L on bridge segments created up to that state.
P4. Widest-path bottleneck log T and length from s_k to each field-HYDRAULIC interval (median over intervals).
Field counterpart for P2: host fault zones of the intervals classed HYDRAULIC during k (counts), shown beside the model shares.

Outputs: out/verify_seq_v1/metrics.csv, pathways.csv, pathways_ref.csv, summary.json (with qc). Figures from these files afterwards.
