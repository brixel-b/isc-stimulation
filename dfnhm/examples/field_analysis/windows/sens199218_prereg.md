# sens199218_prereg (31 Dec 2026): main v16u9 results recomputed on networks 199 and 218 only

Committed before running `sens199218_v1.py`. Decision (Bernard 31 Dec 00:05): the S3.1 match at the PRP2-2 FBG sensors is not a
network filter; it gets one consistency line plus this supplementary sensitivity. DESCRIPTIVE (the subset was chosen after results).

Sets: ALL = 27, 199, 218, 247 (field-like v16u9 networks); SUB = 199, 218. Inputs are frozen outputs only:
out/scen_gk9_v29_seq/v16u8/r<seed>.json (step states), out/windows/pairs.csv and out/onset/pairs.csv (field), out/connectivity_seq_v2.json,
out/critpath_prepost_v1/pairs.csv. No model is run.

1. Dated changes (as fig_seq_v16u9_dates_v1, same pair sets, same two-stage bootstrap, same seeds): pooled median dlog T, dlog S,
   dlog D, onset dlog D_app after each stimulation, with 95 % interval, for ALL and SUB. (With 2 networks the network stage of the
   bootstrap has only 3 distinct draws; reported, not interpreted as a proper interval.)
2. Step increments: median after step k minus median after step k-1 (pre' = 0), per quantity, for ALL and SUB; the stimulation with
   the largest increment of dlog T and of onset dlog D_app.
3. Connectivity: model responding pairs per state (pre', after each step) for each network of SUB, against ALL (from connectivity_seq_v2),
   and the field counts (57 pre, 76 post).
4. Critical paths: shares of fates (UNCHANGED, BY-PASSED, OPENED, CONNECTED AFTER) for ALL and SUB.

"Conclusion changes" if any of: the SUB final (after HS1) median of a quantity in 1 lies outside the ALL 95 % interval; the stimulation
with the largest increment in 2 differs; a fate share in 4 differs by more than 10 percentage points. Otherwise "no change".
Output: out/sens199218_v1/summary.json, dates.csv, increments.csv, connectivity.csv, fates.csv.
