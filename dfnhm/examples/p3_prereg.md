# Phase 3 pre-registration (APPROVED by Bernard 13 Dec 2026 10:28; tagged p3-prereg-20261213 before any Phase 3 output)

**Name:** kinematic reconstruction of the stimulation sequence.
**Question:** how did network connectivity build up through HS2 → HS4 → HS5 → HS3 → HS8 → HS1, and which stimulation contributed most?
**Nature:** forward and kinematic. Hydraulic changes are prescribed from measured interval gains, not computed from hydro-mechanical coupling. Nothing is fitted to the post-stimulation data.

## 1. Ensemble (fixed by Phase 2, frozen tags p2-results-20261213 and p2m-results-20261213)
- **Main:** best fit of each of the 10 admissible networks (27, 31–36, 39–41).
- **Bands:** the 40 RML states (networks 27, 31, 32, 33).
- **Baseline state per member:** segment hydraulic aperture b0 and storage s0 from `Forward(seed).properties(x)`, the same path used by P2M.

## 2. Local change: hypothesis H-Δb
- Every stimulation adds one uniform hydraulic aperture increase, **Δb = 46 µm**. This is the least-squares fit of Δlog T = 3 log10(1 + Δb/b0) to Bernard's six stimulated-interval gains (RMS 0.16 log, R² 0.93). The value is fixed now, before any Phase 3 output.
- **Replay comparison** (not a test): the measured per-interval Δb (37–70 µm). Reported, never used to choose.
- **Added to the segment hydraulic aperture:** b = b0 + Δb on the selected segments. Storage is unchanged (assumption: the storage change from opening is second order for connectivity).
- **Overlaps:** where two stimulations select the same segment, the larger increment applies (max, as in the audited v8 rule), not the sum.

## 3. Spatial extent: two variants
- **A, local (main result):** segments of the stimulated fault zone (STRUCT of the interval) within R_NEAR = 1.5 m of the interval, plus the fractures crossing the interval within 1.5 m. This is the audited v8 patch rule (`_v8_inc`, placement 'real', LAM = 0), reused unchanged.
- **B, patch (bracket):** same zone and crossing fractures, within r_B = √(A/π) of the interval, where A is Villiger's activated area:

  | Stimulation | HS2 | HS4 | HS5 | HS3 | HS8 | HS1 |
  |---|---|---|---|---|---|---|
  | r_B (m) | 4.7 | 8.2 | 9.5 | 5.6 | 6.0 | 6.6 |

- **Rule:** a claim is made only if it holds under both A and B.

## 4. Sequence
- Chronological order HS2 → HS4 → HS5 → HS3 → HS8 → HS1; changes are cumulative.
- That gives 7 states per member: the baseline plus one after each stimulation.

## 5. C4 (HS4 step; main variant A, best fits only)
- **Trace:** the plane 38°/37° through the centroid of the C4 events (excluding the four FBS2 artefact events), intersected with the model section. It is limited to the in-plane extent of the C4 events.
- **Upper bound:** segments within 0.5 m of that trace get b = max(b, 0.1 mm). That is the hydraulic upper bound; the FBG residual opening is mechanical.
- **If the trace crosses no fracture in a network:** that network's C4 case is reported as "not representable". No fracture is added.
- **C4 closed** is the main result itself.

## 6. Metrics
- After each step, the unchanged P2M `state_metrics` (M1–M5), with the cumulative HS event clouds for M3.
- **Primary connectivity metric C:** the median over the 10 injection intervals of T*_IP(25 m), the invasion-percolation bottleneck to reach 25 m from each interval (M5).
- **Secondary metrics:** log T*_tun (M1), d_int of each HS interval (M4), and L90 of the backbone (M2).

## 7. Attribution
- **LOO_h** = C(full sequence) − C(full sequence without h), for each stimulation h.
- **Step increment ΔC_h** = C after h − C before h (order-dependent; reported alongside).
- **Rule:** a stimulation is "most important" if it ranks first by LOO_h in at least 80 % of the 50 states (10 best fits and 40 RML) under A, and also under B. Otherwise the answer is "not resolved".

## 8. Test against the post-stimulation field data (best fits, variants A and B, final state)
- Simulate the post-stimulation test design with the final state, using the same field design and response threshold as FLD3/INV1 (Δp_end ≥ 0.03 kPa).
- **(i) New couplings:** model pairs with no response at baseline and a response after. Report their number and the fraction with an S1-stimulated end, against the field's 19 (18 of 19).
- **(ii) Existing pairs:** median change in log D, against the field's ×2.7.
- **(iii) Interval transmissivity after stimulation:** RMS against the measured values. Under H-Δb this is a prediction; under replay it reproduces the data by construction.
- **Verdict:** each of (i)–(iii) is reported as consistent or not. Consistent means: (i) at least 50 % of model new couplings have an S1 end; (ii) the field median lies inside the 10-network 10–90 % range; (iii) RMS is at most 0.35 log. Nothing is adjusted afterwards.

## 9. Predictions recorded now
- (P1) T*_w rises through the sequence.
- (P2) The S3 backbone metrics (L90 and the backbone of S3 sources) barely change.
- (P3) d_int of the S1 intervals rises more than d_int of the S3 intervals.
- (P4) Under H-Δb, the S1 stimulations (HS2, HS3, HS8, HS1) carry most of the increase in C. HS4 and HS5 contribute little, because their intervals are already well connected (R3, R5 at baseline).

## 10. Rules
- Variants are fixed here: A main, B bracket, C4 once, replay as a comparison. All are reported.
- No parameter is tuned against post-stimulation data. Results are frozen (chattr +i, SHA-256 manifest).
- Tag `p3-prereg-<date>` before running and `p3-results-<date>` after.

## 11. Known limits (to state)
- 2D section.
- Kinematic: no jacking or pressure-dependent aperture.
- Storage held fixed.
- Elements unresolved in Phase 2, so conclusions concern the ensemble.
- Network selection was conditioned on connectivity.
- Background orientations come from the generator, not the borehole logs.
- HS4: our tests give about +60 µm, Krietsch gives Δlog T = 0. Under H-Δb, HS4 gets 46 µm like the others.
