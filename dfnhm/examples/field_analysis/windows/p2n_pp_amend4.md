# Recalibration on pre′ (v16u9): amendment 4, QC-failed cells (2 Jan 2027)

Approved by Bernard on 2 Jan 2027 at 00:50, before the stage-2 choice was computed and before any stage-2 objective was looked at.
Amends `p2n_pp_prereg.md`, `p2n_pp_amend1.md`, `p2n_pp_amend2.md` and `p2n_pp_amend3.md`.

## What happened
Stage 2 (`p2n_run_v4.py`, tag `p2npp-s2-prereg-20270101`, 3f6f0fc0, on Hetzner) passed the cross-machine gate (max relative difference
3.4e-8) and then stopped, as registered, because 21 of 1,120 cells failed the transient mass-balance QC (tolerance 1e-5):

- all are point sources (line 0) at the two highest shifts: +3.5 (7 cells, one network per H value) and +4.0 (14 cells, networks 12
  and 20, every H value). No line-1 cell failed.
- the log keeps only the first 200 characters of each failure, so the failing source was not recorded (my omission in v4).

The diagnostic `qc_diag_p2npp_v1.py` (705410cc; QC only, no objective computed) rebuilt the cell +4.0 / H 120 / line 0 / network 12:
only source inj2p4 fails (relative error 0.88–1.26e-4; the other 8 sources are at or below 1.3e-7), and the error does not fall with a
finer time grid (12, 24, 48 steps per decade; start at 1 s or 0.1 s). The failure is therefore not time discretisation. A precision
floor of the linear solve at high conductance contrast (point source on the high-T inj2p4 link) is the likely cause, not yet tested.

## The rule (decided before any stage-2 objective was looked at)
A4a. A cell that fails QC writes its full QC record to `2a_qcfail/<cell>.json`, and the run goes on.

A4b. Any (line, shift, H) combination with a cell that failed QC, or with fewer than 8 networks, is reported but excluded from the choice,
as combinations with negative storage are (amendment 2). Everything else in the choice is unchanged: median over networks, tie rule,
edge rule. The edge rule is applied to the best eligible combination; if it extends the grid, the new cells follow the same rule.

A4c. Only after `2a_choice.json` is written, the excluded combinations are computed with QC recorded but not gated
(`2a_excluded_descriptive/`, passing cells reused). `2a_excluded_descriptive.json` states whether any excluded combination would have
ranked above the choice. This check is descriptive and never changes the choice. If one would have ranked above, it is reported as a
limitation, and the solver-precision hypothesis is tested before the calibration is used for the paper.

Rejected alternatives: raising the tolerance after the failure (it would look results-driven); a finer time grid (shown not to help);
a solver change now (it would need every line-0 cell recomputed and a new audit).

## Implementation
`p2n_run_v5.py` = `p2n_run_v4.py` (frozen) with A4a–A4c only. It reuses the 1,099 stage-2 cells already written (same code path,
same commit of the model code) and recomputes only the 21 failed cells to record them. Server steps are in `REPRODUCE_p2n_pp_v3.md`.

## Also to check (recorded, not part of this rule)
The 23 Dec calibration (on G1) ran QC on 4 of the 9 sources, and inj2p4 had no link then. Its line-0 cells at high shift are therefore
not known to pass the 9-source QC. Its choice was line 1 (+3.0 / H 20), so it is probably unaffected; this will be checked and recorded.
