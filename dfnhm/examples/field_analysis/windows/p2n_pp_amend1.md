# Amendment 1 to p2n_pp_prereg.md — two stages (1 Jan 2027, before any run)

Approved by Bernard, 1 Jan 2027 16:49 ("a cheaper check first"). Written and committed before any cell of p2n_pp was run; the registration
p2n_pp_prereg.md (27c2c701) was never tagged or used. Tag p2npp-prereg-20270101 goes on the commit that adds this file.

## Change
Stage 1 (new, cloud workspace): the registered procedure (pre′ per cell, v16u9 set-up, same objective, networks, QC gate, tie rule),
restricted to the window around the 23 Dec choice:
shift 2.5, 3.0, 3.5, 4.0 × H 10, 20, 40 m × line source 1 × networks 4, 7, 9, 12, 13, 17, 19, 20 = 96 cells.
Script p2n_run_v3.py --stage 1, outputs out/p2n_pp_v16u9_s1/. Stage 2 = the full registered grid with p2n_run_v2.py, unchanged.

Line source 0 is left out of stage 1: on 23 Dec its best cell (4.06) was far above the line-source optimum (2.17). This is disclosed here
as a choice made knowing the 23 Dec surface on G1, not on pre′.

## Decision rule (fixed now; tolerance 0.01 is my pick: about 0.5 % of the 23 Dec objective, ten times the 23 Dec margin of 0.0012)
Let B be the best window cell (median objective over the 8 networks, ties as registered) and O the 23 Dec choice (+3.0, H 20, line 1).
1. HOLDS: B = O, or median objective(O) − objective(B) ≤ 0.01 and B is not on the window edge.
   The calibration holds on pre′; stop; no stage 2; stimulation results need no rebuild.
2. EDGE: otherwise, if B is on the window edge (shift 2.5 or 4.0, or H 10 or 40): run stage 2 on the server (p2n_run_v2.py,
   REPRODUCE_p2n_pp.md) and read it as registered.
3. MOVED: otherwise (B interior, O worse by more than 0.01): run stage 2 to confirm; if stage 2 also moves the choice, stop and plan the
   rebuild separately (as registered).
Reported in every case: B, O, their objectives and noresp, the whole window table, QC.
