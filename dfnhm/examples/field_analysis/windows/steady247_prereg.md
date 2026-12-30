# steady247_prereg (31 Dec 2026): why the HS5-source steady solve of network 247 fails the imbalance gate

Committed before running `steady247_diag_v1.py`. Diagnostic of the solver, DESCRIPTIVE. Known: fbg_structures_v1/v2, network 247,
HS5 source (INJ1-3), state after_HS4: componentwise residual 1.9e-14 (passes 1e-8), max nodal imbalance 1.64e-6 x Q (fails 1e-6 x Q);
after_HS5 passes (8.5e-9). The bottleneck of INJ1-3 -> PRP1-2/PRP2-2 in after_HS4 is log T -10.5 (very small Q expected).

1. Baseline: steady_refined_v2.radial (Jacobi scaling, 6 refinements), states after_HS4 and after_HS5, network 247, source INJ1-3.
   Report Q, max imbalance / Q, max imbalance / max |q|, the node of the largest imbalance (number of segments, log T of the adjacent
   segments, its pressure) and the log T range of the live network.
2. Extended-precision refinement: same LU, residual computed in np.longdouble, up to 30 refinement steps (stop when the correction
   no longer reduces the max imbalance). Report the same quantities.
3. Effect: max |difference| of the flow share |q|/Q per segment between 1 and 2, and of the flow-share sums within 2 m of the 6 FBG
   sensors (as fbg_structures B4).
Decision (logged now): if 2 passes the unchanged gate (1e-8 componentwise, 1e-6 Q), a solver steady_refined_v3 (= v2 + this
refinement) is written and fbg_structures B4 for 247 is computed with it as fbg_structures_v3 (new pre-registered amendment); if 2 does
not pass, 247 stays excluded from B4 and the cause is recorded.
Output: out/steady247_diag_v1/summary.json.
