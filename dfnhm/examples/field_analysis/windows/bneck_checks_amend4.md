# bneck_checks amendment 4 (2 Jan 2027, ~13:20), before check 4 is computed anywhere
Bernard (12:58): run check 4 (timing) at C1 on all 9 networks, as checks 1-3 (out/bneck_checks_v5_c1), not at C0 as first registered.
Check 4's definition, reading and thresholds are unchanged (bneck_checks_prereg.md: TIMING FOLLOWS if median |d| for the bottleneck exceeds
those for the path's median segment and the off-path control, and Spearman rho(d, S) over the bottleneck perturbations <= -0.5).
Technical changes (bneck_checks_v6.py = v5 + these):
1. The onset mode reads the check-3 rows (segments, S) from a copy of out/bneck_checks_v5_c1/steady_<seed>.json placed in the new output
   folder out/bneck_checks_v6_c1; each copy's SHA-256 must equal the frozen file's (MANIFEST of bneck_checks_v5_c1). v5_c1 is not touched.
2. Pair-states absent from the check-3 rows (the 4 QC-excluded pair-states of network 202, amendment 3) are skipped and listed
   ("not in check-3 rows"), instead of stopping the onset mode with a KeyError.
3. Registered QC kept: transient mass balance gated on each source's base run per state; network 27 run twice from scratch, outputs
   (onset_27.json rows) must be identical.
4. The summary writes checks 1-3 again from the copied rows (they must equal out/bneck_checks_v5_c1/summary.json) and check 4.
Note: the onset code path of bneck_checks_v1-v5 has never been run; it is tested end to end on one network before the full run.
