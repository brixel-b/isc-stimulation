# Connectivity indicators of the 9 field-like networks, pre' and post (25 Dec 2026, descriptive)

Requested by Bernard (19:12-19:13): channelling indicators (Maillot et al. 2016), backbone indicators and radial invasion-percolation
indicators, for network 27 and the other field-like networks, pre- and post-stimulation. Written and committed before any output.
Descriptive: no pass rule, no verdict.

## Networks and states
- G1 (v16u8, 160 m, shift +3.0, H 20 m, line source), networks 27, 59, 87, 194, 199, 202, 218, 231, 247.
- States from out/scen_gk9_v25/v16u8/seg_<seed>.npz: pre' (b_pre), G, K9o and GK9o. "Post" = GK9o (main post state); G and K9o reported
  alongside to separate local opening from bridges.

## Definitions (unchanged code of the pre-registered P2M module, p2m_metrics.state_metrics, 12 Dec 2026)
- Steady-flow setup for the flow indicators: radial, each field source interval at p0 + 10 kPa, the 160 m box edge (all side nodes, 187 for
  network 27) at p0. This sink replaces the drained tunnel nodes of the P2M networks (the G1 model has no tunnel; the transient runs use a
  closed edge, but a steady field needs a sink). Also a linear field (left side p0 + dp, right side p0), network scale.
- Channelling (M2): Maillot d_Q = (sum l|q|)^2 / (sum l q^2) / sum l (fraction of live length that effectively carries flow; small = strong
  channelling); L90 = fraction of live length carrying 90 % of sum l|q|; per source, plus linear.
- Backbone (M2 / dfnhm.backbone.analyse, eps 0.01): topological backbone length (dead ends pruned), flow backbone length (segments with
  |q| >= 1 % of Q), number of fractures on the flow backbone, conductance Q per unit dp.
- Radial invasion percolation (M5, PERC4): from each of the 10 injection intervals, invasion in order of decreasing T; T*_IP(R) = minimum log T
  accepted before the invaded cluster reaches R = 5, 10, 15, 20, 25 m; binding constriction (r_b, log T_b) before 25 m; next constriction
  (min log T invaded after 5 m, up to 25 m).
- Also recorded because the function returns them (not requested): M1 thresholds (logT*_w, logT*_edge, fraction of length above), pair
  bottlenecks, M4 local widest-path bottleneck to the edge.

## Readings (descriptive)
- Per indicator: value pre', post (GK9o) and change, median and range over the 9 networks; network 27 separately; G and K9o alongside.
- Known limitation stated in advance: background fractures sit at the clip floor (log T = -13.5 + 3.0 = -10.5), so the M1 thresholds may
  sit at the floor and carry little information.

Script: indicators_fl_v1.py -> out/indicators_fl_v1.json; figure fig_indicators_fl_v1.
