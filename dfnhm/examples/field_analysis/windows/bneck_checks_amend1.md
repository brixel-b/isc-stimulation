# bneck_checks amendment 1 (2 Jan 2027, ~03:10), written before re-running network 199 and before any check result was read

What happened: `bneck_checks_v1.py steady` finished networks 27, 218 and 247 (outputs not yet read) and stopped at the steady QC gate on
network 199: dir_balance 1.0, ceff_rel_err 2.0, i.e. zero flow reaches the responder.
Cause (inputs only, out/pathmaps_v1/summary.json): in network 199, responder prp1p1 is not connected to the source at T >= 1e-14 in 10
pair-states (HS2, HS4, HS5, HS3, HS8 before/after: listed in the output). pathmaps_v1 built the maximin tree over all segments, sealed ones
included, so it gave those pairs a "path" whose bottleneck is a sealed segment (log T = -15). That is a missing connection, not a bottleneck.
No other network has a pathmaps bottleneck below log T = -14. This is an omission in pathmaps_v1 (mine, 31 Dec), carried into
bottleneck_locations_v1; it is recorded in the log and modelling doc.

Amendment: a pair-state whose pathmaps bottleneck has T < t_connect (1e-14) is DISCONNECTED in the model. It is excluded from checks 1
(path range), 2, 3 and 4, listed in the output with its pathmaps log T, and counted in summary.json (n_disconnected). The network-wide
breadth of check 1 is unchanged. Readings and thresholds are unchanged. Script: `bneck_checks_v2.py` = v1 + this exclusion and a `--seeds`
run of 199 alone; v1's outputs for 27, 218, 247 stand (they have no disconnected pair-state, so v2 would give the same rows).
