# bneck_checks amendment 5 (2 Jan 2027, ~14:30), after the check-4 summary stopped with an error; no check-4 reading was computed or seen
The onset runs finished (9 networks, transient QC gated; network 27 repeated from scratch: rows identical). The summary stopped because the
check-3 rows already hold a column d_off (in-plane distance of the off-path control), which clashes with check 4's d_off (onset change for the
off-path control); the merge renamed both (d_off_x, d_off_y) and the summary found no d_off. The summary wrote pairs.csv before it stopped
(kept as written). This summary code had never run (my test covered the onset mode only).
Fix (bneck_checks_v7.py = v6 + this): the check-3 distance column is renamed dist_off before the merge; the merged table is written to
pairs_v7.csv. Definitions, readings and thresholds unchanged. Checks 1-3 as recomputed must equal out/bneck_checks_v5_c1/summary.json.
