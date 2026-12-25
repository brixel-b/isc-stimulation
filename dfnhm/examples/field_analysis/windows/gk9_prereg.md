# Local S1 gains combined with the bridges, and bridge types with intervals (25 Dec 2026, descriptive; Bernard 13:04)

Written before running.

## A. Combined scenario GK9o
Networks: the 9 field-like networks (27 and the E1 networks 59, 87, 194, 199, 202, 218, 231, 247), local runs. scen_v25.py, K9_BUDGET 5,
SCEN = G,K9o,GK9o. G = gain-matched local opening around each stimulated interval (scen_v9 definition: K1 patch + interval sub-cells,
amplitudes by bisection so that each interval's model gain equals its pulse-refit gain; S1 intervals 0.83-2.10 log, S3 0.25-0.29 log).
GK9o = maximum of the G and K9o increments. Output out/scen_gk9_v25/.
Per network and state (final vs pre'): medians of per-pair dlog T, dlog S, dlog D and onset dlog D_app; S1 contrast s3 (scen_sig_v3:
median cross-hole dlog T of pairs involving an S1 stimulated interval minus the others; field +0.12). Question: does GK9o give both the
S1 contrast and the storage drop with earlier onsets (field: s3 +0.12, dlog S -0.18, dlog D_app +0.19)? Pooled over the 9 as in
seq_e1_summary_v1 (bootstrap over networks and sources, seed 20261225).

## B. Bridge types counting borehole intervals
Re-classify the bridges of abl_e1_summary_v1 (and network 27): each interval gets the zones of the non-borehole segments touching
borehole nodes within 1.0 m of the interval node; a bridge piece that touches a borehole node within 1.0 m of an interval inherits
that interval's zones. A bridge is an S1-S3 link if the union of zones (touching fracture segments plus inherited interval zones)
contains both S1 and S3. Output out/abl_types_v2.json; compared with the v1 classification.

## Wording
Paper term: inter-well connectivity (repeat cross-hole tests: apparent S, onsets, D) vs local (near-well) permeability (single-hole,
pulse tests); reservoir connectivity for the broader implication.
