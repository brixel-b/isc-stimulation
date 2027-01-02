# verify_seq amendment 1 (2 Jan 2027, ~12:25), after verify_seq_v2 at C1 stopped at its final steady QC gate (nothing written).
DISCLOSED: the run printed its per-step log lines for the C1 networks (hits, misses, false alarms, Spearman, changed-length shares, zones)
before the gate failed; those lines were seen. verify_seq is descriptive (verify_seq_prereg.md), and this amendment is technical.
What happened: network 87, source INJ1-3, in the states before HS5 (pre, after HS2, after HS4): INJ1-3 sits in a cluster with no path to the
model edge on the open graph (HS5 creates its connection, pathmaps_v2_c1, bneck_checks_amend2), so the steady radial solve with the edge as
sink has no solution (imbalance 0.21 of Q): 4 solves failed the gate.
Amendment: before each steady solve, the source's connection to the edge is checked on the open graph (dfnhm.paths_graph). An isolated source
gets no solve; the metrics of that state are left empty (hits/misses/false alarms/Spearman of that state; pathway metrics NaN), the row is
flagged isolated_before / isolated_after, and the case is listed in summary.json. Gate limits unchanged. Script verify_seq_v3.py; at C0 it
must reproduce verify_seq_v2_c0 exactly (no isolated source there).
