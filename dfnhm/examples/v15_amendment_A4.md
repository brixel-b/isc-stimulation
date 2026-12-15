# Amendment A4: after Phase 2b — P2M and Phase 3 on both conceptual models (APPROVED by Bernard 15 Dec 2026 11:01 "approved"; tagged v15-A4-prereg-20261215 before any P2M or Phase 3 output for either model)

Written after the Phase 2b results (tags p2b-mb-results-20261214, p2b-v15-results-20261215) and the descriptive diagnostics of 15 Dec
(running log), BEFORE any P2M or Phase 3 output for either model. Amends v15_amendment_A2.md; everything not changed here stands as
pre-registered (p3_prereg.md, v15_prereg.md §5, A2, A3).

## 1. Status fixed by Phase 2b (no change to any rule)
- A2 verdicts: M-B (a) PASS 10, (b) PASS 0.74, (c) FAIL 1.71. v15 (a) FAIL 8, (b) FAIL 0.63, (c) FAIL 1.75. Neither model is accepted.
- Decision (Bernard, 15 Dec 09:52): A2 is NOT changed. Both models are reported as sensitivity cases. Every model result is stated as
  conditional on a baseline that failed its pre-set predictive check. A conclusion is ROBUST only if both models give the same
  direction/verdict; otherwise it is reported as model-dependent.
- The field evidence (Phase 1) carries the paper's claims; the models illustrate the mechanism and test its plausibility. M-B is
  presented first (passes a and b), v15 as the geometry check.

## 2. Post hoc check added alongside (labelled post hoc, does not replace A2 c)
- Held-out whitened RMS restricted to the INJ2-4 held-out pairs (12 rows), best fit per admissible network, median:
  M-B 1.10, v15 0.93 (already computed, p2b_*_diag_heldout.py). Reported next to the pre-registered 1.71 / 1.75, with the reason
  (INJ2-4 is the longest test, 61.8 h, 12 observation intervals, windowed before the tunnel boundary) and the statement that it was
  chosen after seeing the results.

## 3. P2M on both models (unchanged definitions)
- p2m_metrics.state_metrics (M1-M5) and readings R1-R6 exactly as pre-registered, run on the Phase 2b ensembles:
  M-B: best fits of networks 27, 31-36, 39-41 + RML states (27, 31, 32, 33 x 10); v15: best fits of 27, 31, 34-37, 43, 45 + RML
  (27, 31, 34, 35 x 10). R-rules with "8/10" read as "≥ 80 % of the networks" for v15 (8 networks: ≥ 7/8 supported, ≤ 1/8 not).
- Outputs out/p2m_mb, out/p2m_v15; summaries figures_out/p2m_{mb,v15}_summary.json.

## 4. Tunnel-coupling sensitivity (NEW, descriptive, no verdicts)
Reason: the field data carry the tunnel signature, but both models couple the intervals to the tunnel too strongly and too early
(INJ2-4 diagnostics, 15 Dec). Metric definitions are kept; their robustness is tested.
- Variants on the best fits (parameters otherwise unchanged, not refitted): TA = fitted logT_tunnel - 1; TB = TUN_BUF 0.5 m.
  (TUN_SKIN is not used: it has no effect in the inversion forward model.)
- Recomputed: R1-R5 readings (best fits only) and, in Phase 3, the step metrics of variant A (best fits only).
- Reported per reading: unchanged / direction kept but size changed by > 50 % / direction flipped, per model.
- Classification used in the paper: a conclusion is tunnel-robust if its direction holds in base, TA and TB for both models.
- Already known from the preview (M-B network 36): the d_int S1-vs-S3 contrast collapses under TB; the paper's S1-vs-S3 statement
  therefore rests on invasion percolation (R5, tunnel-independent), with d_int (R3) as support.

## 5. Phase 3 on both models
- p3_prereg.md unchanged (H-Δb Δb = 46 µm, variants A local / B patch, C4 once, replay as comparison, primary metric C = median
  T*_IP(25 m), attribution rule, field test (i)-(iii), predictions P1-P4), with the v15_prereg.md §5 changes for both models
  (both calibrated at F = +2.0): (a) increments in field-equivalent apertures, model increment = Δb x 10^(F/3) (also for the C4 bound
  and the replay); (b) SECONDARY variant (sensitivity, no verdicts): measured interval ΔlogT as a uniform multiplier on every cell of
  the patch.
- Ensembles: as in §3 (best fits for steps and field test; best fits + RML for the leave-one-out attribution).
- Attribution rule for v15: "≥ 80 % of the states" applies to its 48 states unchanged.

## 6. HS2 flag (NEW)
- INJ1-1 is the HS2 interval. Both models fail to reproduce the INJ1-1 <-> PRP1-1 link in either direction (Phase 2b diagnostics).
- The HS2 step is reported with this flag. For every Phase 3 verdict, the dependence on HS2 is reported from the existing outputs:
  the HS2 leave-one-out term LOO_HS2 and the verdict recomputed without HS2 in the sequence (descriptive).

## 7. Reading and reporting
- Robustness table: each R-reading, each Phase 3 verdict and prediction P1-P4: M-B | v15 | agree? | tunnel-robust? | HS2-dependent?
- Absolute metric values (p/p_c, L90 %, thresholds) are reported as 2D-model values, not as rock properties.
- Limitations stated: 2D section with one global scaling factor; INJ1-1 <-> PRP1-1; early far-field boundary on INJ2-4;
  same-borehole pairs; storativity bias; baseline parameters not individually resolved.

## 8. Compute and rules
- Scope confirmed with the approval: tunnel sensitivity on best fits only (Phase 3: variant A only). Server (CCX33, 8 vCPU): one package running P2M (both models), the tunnel sensitivity and Phase 3 (both models). Portability gate
  first (A3 tolerances). Estimated 6-10 h in total; estimate to be refined with a timing test before upload.
- Tags: v15-A4-prereg-<date> before running; p2m-{mb,v15}-results-<date> and p3-{mb,v15}-results-<date> after. Results frozen
  (chattr +i, SHA-256 manifests). Nothing tuned against post-stimulation data.
