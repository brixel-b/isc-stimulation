# Amendment 3 to p2n_pp_prereg.md — point-source check corrected (1 Jan 2027, before stage 2)

Written after check_preprime_v2.py (out/preprime_check_v2.json) and before any stage-2 cell. No stage-2 setting changes.

check_preprime_v2.py, check (b) ("pre′ identical with line source 0 and 1") failed because it was ill-posed: with point sources the site model
represents the boreholes differently (e.g. network 4: 79,017 segments and no borehole sub-cells with line 0, 80,076 segments and 1,769 borehole
sub-cells with line 1; each interval is conditioned on one element with line 0, on 2-17 fractures with line 1). The arrays cannot be identical.
Checks (a) (preprime_v2 = preprime, 34 cases) and (c) (mass balance with line 0 on all 9 scored sources, 4 networks, max relative error 4.2e-6)
passed. Check (d) recorded negative sub-cell storage at −0.5 only (74,602 sealed sub-cells, network 4), none from 0.0 upward.

Replacement check (b′), check_preprime_v3.py: with line 0 the conditioning is exact (max |dev| ≤ 1e-12 log), the closed length share is within
0.01 of line 1, no interval is all-sealed, and the minimum sub-cell storage is positive, on networks 4, 7, 9, 12 at +3.0. Stage 2 runs only if it
passes. Everything else in amendment 2 is unchanged.
