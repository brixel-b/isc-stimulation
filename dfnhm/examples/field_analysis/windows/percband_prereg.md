# Damage-zone percolation band, dead ends vs apparent storativity, breadth of the conductance distribution: pre-registration (30 Dec 2026)

Approved by Bernard 30 Dec 2026 02:33 ("yes") on the defaults proposed at 02:30 (review doc sections 8b-8d, proposals 1-3). Written and
committed before any of these analyses is run. Known before: onsetscale results (critical bonds mostly fault-core segments; background
percolation parameter 5.93, range 5.59-6.36); cp_upscale_v3 H1 (log C_eff vs log T_c, rho 0.98, slope 0.92); model logS per pair exists
in out/scen_gk9_v28/v16u8/r<seed>.json (states pre and GK9o2m). No dead-end, breadth or damage-zone percolation number has been computed.

Networks: the 9 field-like v16u8 networks (27, 59, 87, 194, 199, 202, 218, 231, 247), 160 m, environment as critbond_v2 / onsetscale_c
(P2N_BC noflow, OVR_SITESEC sitesec_v16, IV_T0 refit_v2), build wrapper installed after setup_env, segment apertures from
out/scen_gk9_v28 with the seg_i/seg_j check. No flow is solved: logS comes from the stored windowed fits of scen_v28.

## P. Damage-zone (S1) directional percolation band
- Fractures: generated damage-zone fractures of the S1 family (zone family S1, not core, not borehole), clipped to the box B = bounding
  box of all well nodes enlarged by 5 m on each side. Cores excluded (they span along strike trivially). S3 damage reported the same way,
  descriptive.
- Directions: d_iw = axial mean (angle doubling) of the source -> observer vectors of the field pairs with an onset before stimulation
  (onsetscale part O pairs), in model coordinates; d_perp = perpendicular. Spanning along d: a cluster of intersecting fractures touches
  both faces of B's projection extent along d, i.e. contains fractures reaching within 0.5 m of the minimum and of the maximum of the
  projection of B onto d (B's corner projections).
- Density factor f in {0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3}: for each network, pool its S1 damage fractures with those of the next
  two networks in the seed list (cyclic): 3 x actual density; draw a random subset of fraction f/3 of the pool (10 draws per f and network,
  seed 20261230); intersections computed exactly for segment pairs. Percolation probability P(f) over 90 draws per f.
- Fit: P(f) = Phi((f - f50)/s), least squares on the 9 points; band f10, f90. Reading per direction: f = 1 (actual density) BELOW BAND if
  1 < f10, IN BAND if f10 <= 1 <= f90, ABOVE BAND if 1 > f90. Also reported: P(1) directly.

## D. Dead ends vs model apparent storativity
- Per network and state (pre, GK9o2m): graph of segments with T >= 1e-14 (boreholes as conduits). Biconnected components and the
  block-cut tree are computed once per network and state. Per field pair (source -> observer with a model logS in that state and both well
  nodes in one component): backbone blocks = blocks on the block-cut-tree path from the source node to the observer node; dead-end
  segments = segments of that component not in backbone blocks (Yoon et al. 2023 definition).
- Dead-end share DE = sum(L b) of dead-end segments / sum(L b) of all component segments, counting segments whose midpoint lies within
  10 m of the source or the observer well node (L = seg_len, b = aperture of that state).
- D1 (primary, state pre): statistic = mean over networks of the Spearman rho(DE, logS) across that network's pairs (networks with >= 6
  pairs); one-sided permutation test, labels permuted within networks (10000, seed 20261230). Prediction: rho > 0 (more dead-end volume,
  more apparent storage). SUPPORTED if p < 0.05 and statistic > 0; NOT SUPPORTED otherwise.
- D2 (same, state GK9o2m) and D3 (change: rho(DE_after - DE_before, logS_after - logS_before), same test): reported with the same rule.
- Descriptive: median DE before and after; share of pairs whose DE fell.

## B. Breadth of the conductance distribution (Charlaix et al. 1987)
- Pairs: the 38 pairs of cp_upscale_v3 (stimulated interval -> K9o2 target), state pre, connected ones. Neighbourhood: segments of the
  pair's component with midpoint within 10 m of either well node. r = 1/T. Breadth ratio R = r_max / mean(r over segments with
  T >= T_c), T_c = the pair's critical bond (cp_upscale_v3 pre_P_logTc). Threshold R* = 1 + t / (1 - 1/x), t = 1.3, x = network
  background percolation parameter / 5.6 (onsetscale c_perc.json); if x <= 1 the condition is reported as undefined.
- B1: share of pairs meeting R > R* (descriptive).
- B2 (primary): Spearman rho between the spread sigma(log10 T) of the neighbourhood and |residual| of log C_eff on log T_c (OLS over the
  connected pairs, pre). Prediction: rho < 0 (broader distribution, better critical-path control). One-sided permutation over pairs
  (10000, seed 20261230). SUPPORTED if p < 0.05 and rho < 0.

## QC and rules
QC record in each output (key qc: dfnhm.qc.settings(), environment, seeds, input hashes). Outputs out/percband/ (p_band.json,
d_deadend.csv, d_summary.json, b_breadth.csv, b_summary.json); new names, never overwritten; frozen with chattr +i and a SHA-256 manifest.
Tags (Bernard, laptop): percband-prereg-20261230 on this commit; percband-results-20261230 on the results commit. Anything decided
after seeing results is labelled descriptive.
