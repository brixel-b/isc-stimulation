# GK9o re-run with the new interval gains (28 Dec 2026, descriptive; Bernard 02:54 "Yes")

Written before running. Same as gk9_prereg.md part A (9 field-like networks 27, 59, 87, 194, 199, 202, 218, 231, 247; K9_BUDGET 5;
SCEN = G,K9o,GK9o; summary statistics, pooling and bootstrap as gk9_summary_v1) with ONE change: the gain targets of the
gain-matched opening G are the values of record decided on 28 Dec (same-method pulse-test refits, measured compliance,
out/gains_prepost_v1.csv, selection "all"):
inj1p1 1.006, inj1p2 2.578, inj1p3 1.065, inj1p4 0.850, inj1p5 2.415, inj2p1 1.373 (was 0.83, 1.06, 0.29, 0.25, 2.10, 1.48).
Code: scen_v26.py (scen_v25 with these targets read from the CSV), summary gk9_summary_v2.py; outputs out/scen_gk9_v26/, out/gk9_summary_v2.json.
K9o does not depend on the gains; its results are a reproducibility check against v25.
Reported side by side with v25. Questions as before: S1 contrast s3 (field +0.12), dlog S (field -0.18), onset dlog D_app (field +0.19).
