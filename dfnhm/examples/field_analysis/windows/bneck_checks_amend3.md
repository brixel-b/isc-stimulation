# bneck_checks amendment 3 (2 Jan 2027, ~10:20), written after bneck_checks_v4 stopped at the steady QC gate on C1 network 202 and BEFORE
any C1 summary or reading was computed.
What happened: one steady solve in network 202 has a maximum-principle excursion of 7.0e-7 (registered limit 1e-8); its other QC values pass
(relative residual 3.3e-16, two-end balance 3.8e-5, flux consistency 7.9e-8). A solver precision effect in one solve, not a disconnection.
Amendment (as for the recalibration, amendment 4 of p2n_pp, Bernard 2 Jan: exclude + check): a pair-state any of whose solves fails the
registered gate is excluded from checks 1-3 and listed (qc_excluded) with its failed QC values; the gate limits are NOT changed. The counts
of excluded pair-states per network are reported with the readings. Script bneck_checks_v5.py; C1 rerun for all 9 networks into
out/bneck_checks_v5_c1. The partial out/bneck_checks_v4_c1 (8 networks) is kept and frozen; v5 rows must equal v4's where nothing is excluded.
