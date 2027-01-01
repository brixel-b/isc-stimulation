# Amendment 2 to p2n_pp_prereg.md — fixes of the 1 Jan audit, before stage 2 (1 Jan 2027)

Approved by Bernard, 1 Jan 2027 20:39 ("let's go and do everything"). Written and committed before any stage-2 cell runs. Source: independent
review audit/code_audit3_20270101/REPORT.md and audit_p2npp_v1 (out/audit_p2npp_v1). Stage 1 (out/p2n_pp_v16u9_s1) is unchanged and stands.
Stage 2 now runs with p2n_run_v4.py (not p2n_run_v2.py); outputs out/p2n_pp_v16u9_s2/. Server instructions: REPRODUCE_p2n_pp_v2.md.

## What the audit established (for the record)
- The new code path reproduces the 23 Dec Phase 2a medians exactly with the 23 Dec set-up on G1 (2.174712 and 2.175904 at +3.0 and +3.5/H 20).
- The stage-1 move is caused by pre′: 23 Dec 2.175 / 2.176 → + refit interval T 2.172 / 2.173 → + link 2.094 / 2.171 → + pre′ 3.159 / 2.638
  (+3.0 / +3.5, H 20, line source).
- Found correct: pre′ shift-correct, override reaches every scored quantity, QC on the scored state, objective, choice and edge rule.

## Changes (grid, networks, objective, median choice, edge rule and tie rule unchanged)
1. F2 storage: pre′ is built with preprime_v2 (arrays identical to preprime, checked), which records the minimum sub-cell and segment storage.
   A combination with any cell of negative sub-cell storage is reported but cannot be chosen. (MA4 gives negative storage at shifts ≤ −0.5;
   on 23 Dec those shifts scored 35–76 times the optimum.)
2. F3 QC: the transient mass balance is checked and gated for every source that carries a fitted row (9 sources), not 4.
3. F5 records: each cell stores the environment the model modules actually read after set-up, the CAL file, H, rate factor, site module,
   interval-T source, the SHA-256 of the link file and the git commit and dirty state; the cell asserts that CAL equals its (shift, H, line).
4. F6 cross-machine gate: the 96 stage-1 window cells are computed first and must match out/p2n_pp_v16u9_s1 (objective within 1e-6
   relative, identical noresp); otherwise the run stops before the rest of the grid. The gate file is kept either way.
5. F10 environment: the run refuses to start if any model switch or OVR_* other than the four registered ones (and P2N_TMP) is set.
6. F9 point sources: before stage 2, check_preprime_v2.py checks that pre′ is identical with line source 0 and 1 and that the mass balance
   passes with line 0 for all scored sources; a failure stops stage 2.
7. F7 corrections: amendment 1's command should read `python3 -I -B p2n_run_v3.py --np 2` (there is no --stage argument; the run of record
   used this). The smoke-test paths in the docstrings of p2n_run_v2.py and p2n_run_v3.py are wrong (the smoke cell was written to
   out/p2n/_smoke_v2 by an earlier draft, bit-identical to the stage-1 cell). The registration's "floating-point floor" for the conditioning
   deviation is wrong: it comes from the 1e-15 of closed sealed fractures in the diagnostic sum and scales as 10^−shift (F4); it is recorded,
   not gated.
8. F8 freezing: the scripts of record of this analysis are frozen (chattr +i) and listed in MANIFEST_code_p2npp_20270101.sha256:
   p2n_run.py, p2n_core.py, preprime.py, preprime_v2.py, p2n_run_v2.py, p2n_run_v3.py, p2n_run_v4.py, check_preprime_v1.py,
   check_preprime_v2.py, audit_p2npp_v1.py, baseline_v2.py, baseline_v3.py.

## Modelling reservation (F2b, for the docs)
Under MA4, the storage removed when a sealed fracture is closed depends strongly on the shift: about 4 % of its storage at +3.0, about
99 % at 0.0. Calibration cells at different shifts therefore differ in the storage treatment of sealed fractures as well as in transmissivity.
Model storage signatures (dlog S, onsets) are read with this caveat.

## Reading (unchanged from the registration and amendment 1)
If stage 2 confirms a choice different from +3.0 / H 20 / line source: stop, and plan the consequences separately (robustness of the
headline model results across calibrations on pre′ first; rebuild of the field-like selection and E1 only if those results change).
