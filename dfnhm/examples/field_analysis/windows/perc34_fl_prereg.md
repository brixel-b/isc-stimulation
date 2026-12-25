# PERC3 / PERC4 (radial critical path, continuum vs critical path, invasion percolation) on the 9 field-like networks (25 Dec 2026)

Requested by Bernard (20:22-20:23: "critical path checks ... PERC3 R2, PERC3 R1, PERC4 T1 ... radial critical path analysis").
Re-application of the pre-registered PERC3 (perc3_radial.py, 9 Dec) and PERC4 (perc4_radial_theory.py, 9 Dec) to the current model.
Definitions and rules unchanged except the items listed under "Adaptations". Written and committed before any output.

## Networks and states
G1 networks 27, 59, 87, 194, 199, 202, 218, 231, 247 (160 m, shift +3.0, H 20 m, line source); segment apertures from
out/scen_gk9_v25/v16u8/seg_<seed>.npz. States pre', G, K9o, GK9o. PRIMARY post state = GK9o (rules applied to pre' -> GK9o);
G and K9o reported with the same statistics (descriptive), to separate local opening from bridges.
(Assumption stated by Claude because Bernard left the states question open: same choice as indicators_fl and localind.)

## PERC3 (unchanged definitions)
Sources: the 10 injection intervals inj1p1..inj2p5 in the main cluster. Widest-path bottleneck b(v) (max-min of segment log T, all
segments incl. borehole extras as in PERC3); T*_rad(R) = max of b(v) over nodes at distance >= R; R = 5, 10, 15, 20, 25 m.
Radial conductance G(R): steady flow, head 1 at the source, 0 at all nodes at distance >= R (component of the source).
- R1 per interval: Delta log T*_rad(20) (post - pre) > +0.05 in >= 80 % of networks -> RAISED; < -0.05 in >= 80 % -> LOWERED; else UNCHANGED.
- R2 radial critical-path check: Spearman over all (network, interval, state) of log G(20) vs log T*_rad(20): rho >= 0.7 CPA HOLDS;
  0.4-0.7 PARTIAL; < 0.4 FAILS. Secondary: the same on the changes.
- R3 (descriptive): median Delta log T*_rad(R) per R.
- R4 (descriptive): Spearman over intervals of median Delta log T*_rad(20) vs median field Delta log D (Theis, usable pairs,
  data/cri_paired_D_v12.csv, as PERC3) of pairs with that interval as source.

## PERC4 (unchanged definitions)
- T1: T_app(R) = G(R) ln(R/r0)/(2 pi), r0 = 0.5 m; predictors from segments of the source's component with midpoint within R:
  P_H (length-weighted harmonic mean T), P_G (geometric), P_D (weights l/max(r,0.5)^2), P_C = T*_rad(R). Spearman of each with
  log T_app over (network, interval, state); bootstrap over networks (2000) of rho_C - max continuum rho.
  Rule (R = 20 m, levels): gap >= 0.10 and 95 % CI lower > 0 -> CRITICAL PATH BETTER; gap <= -0.10 and CI upper < 0 -> CONTINUUM BETTER;
  else COMPARABLE. Same for the changes (secondary).
- T2a: invasion-percolation T*_IP(R) equals T*_rad(R) for all cases (|diff| < 1e-9) -> EQUIVALENT.
- T2b (descriptive): binding constriction before 25 m: r_b pre and post, fraction r_b <= 5 m, fraction relocated, by structure.

## Adaptations (stated in advance)
- Levels statistics pool pre' and the primary post state (GK9o) only, as PERC3/4 pooled PRE and POST; G and K9o are reported separately.
- n = 9 networks: ">= 80 %" means >= 8 of 9. Bootstrap resamples the 9 networks.
- No tunnel, no box faces involved (radial measures), as in PERC3/4.

Script: perc34_fl_v1.py -> out/perc34_fl_v1/r<seed>.json; summary perc34_fl_summary_v1.py -> out/perc34_fl_v1/summary.json.
