# cp_upscale — pre-registration (29 Dec 2026)

Critical-path upscaling of inter-well conductance in the 9 field-like networks, before and after stimulation.
Written and committed before any run; Bernard tags `cp-upscale-prereg-20261229` from his laptop. Anything decided after
seeing results is labelled descriptive; amendments are logged in the running log before use.

## Question
Does inter-well connectivity follow the critical bond of the widest path (critical-path analysis, Ambegaokar–Halperin–Langer,
Katz–Thompson), rather than average segment transmissivity along the path or the local (near-well) gain at the source interval?

## Already seen (descriptive, not tested here)
redbond_v1 and critbond_v2 (commit b8bbcaca): 38 pairs; in all 34 pairs connected before, the widest path reroutes;
median Δlog T_c = +0.70; the 4 pairs not connected before become connected through a bridge that is a red bond.
C_eff has not been computed for any pair.

## Data and states
- Networks 27, 59, 87, 194, 199, 202, 218, 231, 247 (v16u8, 160 m); states pre′ and GK9o2m from `out/scen_gk9_v28/v16u8/seg_<seed>.npz`.
- Pairs: the 38 (stimulated interval fw.Z.INJ[HS] → K9o2 target) of the scen_v28 `k9` records, as in critbond_v2.
- Graph quantities (T_c, path means) exactly as critbond_v2: segments with T ≥ 1e-14 m²/s, boreholes as conduits,
  maximum spanning tree, ties broken by rounded log T then segment id.

## Measures
- **C_eff (primary response):** two-point steady conductance between the source interval and the target well:
  p = 1 at the source well node, p = 0 at the target well node, no-flow outer boundary, all other segments and boreholes as in the
  model of record; C_eff = |Q_source| / Δp. Solved with the gated steady solver (`t_connect=1e-14`, `steady_qc`, maximum-principle
  tolerance 1e-8); a failed QC gate stops the run. QC record stored under key `qc` with `dfnhm.qc.settings()`.
- **T_c:** critical (bottleneck) transmissivity of the widest path.
- **Path means:** arithmetic, geometric and harmonic means of T over the segments of the widest path (by segment, unweighted).
- **Local gain:** Δlog T of the segments incident to the source interval's well node (mean of log T, after minus before).

## Hypotheses and criteria
All logs are log10. Uncertainty: cluster bootstrap over networks (2000 draws, seed 20261229), 95 % percentile intervals.

- **H1 (scaling).** Pooling all pair-states with a connection (34 pairs × 2 states + 4 pairs after only = 72), regress log C_eff on log T_c.
  SUPPORTED if Spearman ρ ≥ 0.7 and the 95 % interval of the OLS slope contains 1. PARTLY if ρ ≥ 0.7 and the slope interval
  excludes 1 (report the slope). NOT SUPPORTED if ρ < 0.7.
- **H2 (critical bond beats path means).** Leave-one-network-out RMSE of a linear fit of log C_eff on each predictor
  (log T_c; log arithmetic, geometric, harmonic mean). SUPPORTED if log T_c has the lowest RMSE of the four.
  Otherwise report which predictor wins and by how much.
- **H3 (gain follows the critical bond).** Over the 34 pairs connected before: SUPPORTED if Spearman ρ(Δlog C_eff, Δlog T_c) ≥ 0.5
  and exceeds ρ(Δlog C_eff, local gain). NOT SUPPORTED otherwise (report both).

## Sensitivity (reported beside the primary result, do not change the verdicts)
- S1: conductance weights T/L (segment length) in place of T for the graph quantities.
- S2: drained outer edge (outer_nodes = bounding-box nodes, as bnd1) for C_eff.
- S3: graph cut t = 1e-16 in place of 1e-14.

## Exclusions
A pair whose source and target are not connected at t_connect in a state is excluded from that state (listed). A pair whose solve fails
QC stops the run; the fix is logged as an amendment before rerunning.

## Field (descriptive only, no verdict)
For intervals with both pulse-test local Δlog T (fig_gain_t0 v7 data set) and cross-hole responses (FLD3 pairs, class both),
Spearman of the local gain at the source against the cross-hole change (Δlog of late Δp/Q, and dD where fitted), to show whether
local and inter-well gains come apart in the field as critical-path theory implies.

## Outputs
`windows/cp_upscale.py` → `out/cp_upscale/` (pairs.csv, qc/, summary.json); figure `fig_cp_upscale_v1`; frozen with a manifest;
results commit tagged `cp-upscale-results-DATE` by Bernard. Running log and ISC modelling v3 updated with the result.

## Amendment 1 (29 Dec 2026, 14:20, before any statistic was computed)
cp_upscale.py (v1) stopped at network 247 (pre' or post, two-point solve, no-flow edge): steady_qc's own maximum-principle count
(tolerance 1e-9 of the head range) found 76 nodes out of range, largest excursion 5.1e-9 of the range; residual 2.8e-16, balance 9.3e-5
(< 1e-4). v1 gated on that count in addition to the pre-registered tolerance, so it was stricter than this pre-registration
("maximum-principle tolerance 1e-8", as xh_mean_v5 and the fig_*_v7 scripts). Fix: cp_upscale_v2.py gates on rel_residual <= 1e-8,
balance <= 1e-4 and largest excursion <= 1e-8 of the range; steady_qc's 1e-9 count is stored in the QC record but not gated.
All 9 networks are rerun with v2 into out/cp_upscale_v2/ (v1's partial outputs in out/cp_upscale/ are kept and not used).
No pair-level value or statistic had been looked at; only the QC records of v1.

## Amendment 2 (29 Dec 2026, 14:35, Bernard's choice, before any statistic was computed)
cp_upscale_v2 stopped at network 247: before-stimulation two-point solves have a source/target flux balance of 1.09-1.25e-4 (limit 1e-4),
with residual 3e-16 and no excursion; 5, 20 or 50 refinement sweeps do not reduce it (round-off floor; source and target fluxes
differ by about 2e-4, about 1e-4 in log C_eff). Fix (Bernard, 14:35): for the two-point solves only, the balance limit is 1e-3;
C_eff = mean of |source flux| and |target flux|, and their relative difference is stored per solve as the C_eff error.
Residual <= 1e-8 and excursion <= 1e-8 unchanged. cp_upscale_v3.py reruns all 9 networks into out/cp_upscale_v3/;
v2's partial outputs are kept and not used. Only QC records had been looked at.
