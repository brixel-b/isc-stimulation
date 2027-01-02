# Four checks of the bottleneck (maximin) diagnostic on v16u9: pre-registration (2 Jan 2027)

Approved plan: Claude Doc "Four checks of the bottleneck (maximin) diagnostic on v16u9" (Bernard, 2 Jan 2027, about 02:40).
Written and committed before any of these quantities was computed. Script: `bneck_checks_v1.py`.

## Why
We no longer use critical-path analysis (CPA) as a predictive method. The weakest link (bottleneck) on the maximin path between a
stimulated interval and a responding interval is used as a descriptive diagnostic (bottleneck_locations_v1, pathmaps_v1). Four
cautions from the literature (Bernabé & Bruderer 1998: flow bypasses the critical path; Hunt 2004: CPA fails near threshold; Hunt &
Sahimi 2017: CPA needs broad, independent conductances; Davy et al. 2024: slow velocities come from low head gradients, not low T) are
tested here on the model.

## Model, states, pairs
- v16u9 (sitesec_v17, inj2p4 link, IV_T0 refit_v2), closed 160 m edge (P2N_BC noflow), calibration C0 = +3.0 / H 20 / line 1
  (out/p2n/v16u8_L160_noflow/2a_choice.json), the calibration of the current readings. Repeated at C1 only if the robustness test
  (robust_cal_prereg.md) says the states must be rebuilt.
- Networks 27, 199, 218, 247 (the field-like networks of v16u9, as in pathmaps_v1).
- States: out/scen_gk9_v29_seq/v16u8/seg_<seed>.npz, b_* and s_*; for stimulation k in field order (HS2, HS4, HS5, HS3, HS8, HS1),
  "before" = state before step k, "after" = state after step k.
- Pairs and bottlenecks: out/pathmaps_v1/summary.json and paths_<seed>.npz (pair = stimulated interval -> interval classed HYDRAULIC
  during k, hs_monitor_v4; bottleneck = lowest-log T non-borehole segment on the maximin path, boreholes as always-open conduits, ties by
  log T rounded to 9 decimals then segment id). One pair-state = one bottleneck record. Nothing is re-selected here.

## Checks and readings
T = rho g b^3 / (12 mu) per segment; open = T >= 1e-14 (t_connect of the steady solver).

**Check 1, breadth.** For each network and state: the 10-90 % range of log T over open non-borehole segments; for each pair-state: the
same range over the non-borehole segments of its maximin path. Reading: BROAD if the network range is at least 2 decades in every
network and state; otherwise NOT BROAD, with the failing cases listed. (The 2-decade bar is my choice; the sources give no number.)

**Check 2, funnelling.** Two-point steady solve on the pair-state (dfnhm.steady.solve, head 1 at the source well node, 0 at the
responder well node, no-flow outer edge, t_connect 1e-14), gated as in cp_upscale_v3 (steady_qc relative residual <= TOL_STEADY,
Dirichlet balance <= 1e-3, solver outflow vs flux sums <= 1e-3, |outflow| at the two nodes agree within 1e-3, segment-flux sum at the source vs outflow <= 1e-3, maximum-principle excursion <= 1e-8). C_eff = mean of |outflow| at the
two Dirichlet nodes. Segment flow q_e = c_e (p_i - p_j) with c_e = dfnhm.flow.conductance; f = |q_bottleneck| / C_eff.
Reading: FUNNELLED if the median f over all pair-states is at least 0.8; otherwise NOT FUNNELLED. Per-state medians (before, after)
are also reported.
Descriptive (plan item): for each "after" pair-state, the share of the step's change in log C_eff that the path carries =
(log C_eff with only the path's segments set to their after-step T - log C_eff before) / (log C_eff after - log C_eff before),
reported where |change| >= 0.05 decades.

**Check 3, conductance response.** For each pair-state, three perturbations, each alone: T x 10 (b x 10^(1/3)) on
(a) the bottleneck; (b) the median segment of the path (non-borehole path segment with the median log T, ties by segment id);
(c) an off-path control: the open non-borehole segment that is on none of the stimulation's paths in that state, whose midpoint lies
within 5 m of the bottleneck's midpoint and whose |log T - log T_bottleneck| <= 0.5, choosing the smallest |log T difference|, then the
smallest distance, then the smallest segment id (deterministic instead of random, standing rule 2; missing if none qualifies).
S = log10 C_eff(perturbed) - log10 C_eff(state). Reading: BOTTLENECK CONTROLS if the median S for (a) over all pair-states exceeds
0.5 and, in at least 3 of the 4 networks, the network median S for (a) exceeds the network medians for (b) and for (c); otherwise NOT.

**Check 4, timing.** Same three perturbations; the pair's onset is recomputed with the model's onset code (p2n_core.Model.features on
the pair alone, the state's b and s, fw.properties overridden as in baseline_v2), for pairs in the field pair table (noise sigma known);
the others are listed and skipped. d = log10 t_on(perturbed) - log10 t_on(state). Reading: TIMING FOLLOWS if the median |d| for (a)
exceeds the medians for (b) and (c), and Spearman rho(d, S) over the bottleneck perturbations is <= -0.5; otherwise NOT.
(Sign: the approved plan wrote "Spearman >= 0.5". A wider bottleneck raises C_eff (S > 0) and should shorten the onset (d < 0),
so the registered bar is the same magnitude with the physical sign, rho <= -0.5. Flagged to Bernard before running.)
Descriptive: from the check-2 solve, |head drop| across the bottleneck divided by the median |head drop| of the path's segments.

## QC
Steady solves gated as above; transient mass balance (dfnhm.qc.transient_qc) on each source's base run per state, gated;
dfnhm.qc.settings() stored. Network 27 is run twice from scratch and must give identical outputs. Outputs in out/bneck_checks_v1/,
JSON/CSV only, frozen with a SHA-256 manifest. Anything computed beyond this list is labelled descriptive.

## Where
Checks 1-3 in the cloud workspace; check 4 on Hetzner after the robustness run (or in the cloud if faster in practice).
