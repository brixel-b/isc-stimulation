# Local channelling and backbone indicators, 9 field-like networks, pre' and post (25 Dec 2026, descriptive)

Requested by Bernard (19:33, "yes" to: compute channelling and backbone locally, to see whether flow concentrates through the opened
constrictions). Follows indicators_fl_v1, where the domain-scale (160 m) steady-flow indicators did not change while the radial
invasion-percolation constrictions within 25 m opened. Written and committed before any output. Descriptive (model-internal; the
pre-registered field test of H-B is hb_field_prereg.md and is not repeated here).

## Networks, states, pairs
- G1 networks 27, 59, 87, 194, 199, 202, 218, 231, 247; states pre', G, K9o, GK9o (out/scen_gk9_v25/v16u8/seg_<seed>.npz). Post = GK9o.
- Pairs: the field pairs of the model (p2n_core.Model.pairs: pre-stimulation RESPONDS or NO RESPONSE, both intervals in the model).

## Indicators
1. Dipole (per pair, per state): steady flow with the source interval at p0 + 10 kPa and the observation interval at p0, no other sink
   (closed edge, as the transient runs). On that field:
   - Maillot d_Q = (sum l|q|)^2 / (sum l q^2) / sum l over live segments (small = strong channelling); L90 (fraction of live length
     carrying 90 % of sum l|q|); flow-backbone length (segments with |q| >= 1 % of Q); pair conductance log10(Q / dp).
   - Bottleneck of the pair: the minimum-T segment on the widest (max-min) path between the two intervals (borehole segments infinitely
     conductive), found on the maximum spanning tree. Share s_b = |q_b| / Q of the dipole flow through that segment.
     s_b is computed (a) at the PRE bottleneck segment in every state, and (b) at each state's own bottleneck.
2. Local radial window (per source interval, per state): the radial steady field of indicators_fl_v1 (source at p0 + dp, 160 m edge at p0),
   restricted to segments whose midpoint lies within 25 m of the source: d_Q,25 and L90,25 computed on those segments only.

## Readings (descriptive, directions stated in advance)
- R1 concentration: median over pairs of the change pre -> post in dipole d_Q; H-B direction: d_Q decreases (flow more channelled).
- R2 bottleneck share: median over pairs of the change in s_b at the pre bottleneck; H-B direction: increases.
- R3 association across pairs, per network: Spearman rho between the bottleneck opening (change in the pair's widest-path bottleneck
  log T) and (i) the change in s_b (expected > 0) and (ii) the change in dipole d_Q (expected < 0). Summary: median rho over the 9 networks
  and the number of networks with the expected sign.
- Wording: "consistent with H-B" if R1 and R2 have the stated direction in >= 7/9 networks; "not consistent" if in <= 2/9; else "mixed".
  Network 27 reported separately. G and K9o shown to separate local opening from bridges.
- R4 local window: median change in d_Q,25 per source and network (no direction assumed: opening near the source may concentrate or
  spread flow).

Script: localind_v1.py -> out/localind_v1.json.
