# Bridge ablation in the field-like networks and structural/backbone comparison (25 Dec 2026, descriptive; Bernard 11:22)

Written before running.

## A. Leave-one-out bridge ablation
Networks: the E1 field-like networks with more than one bridge in the local runs (59, 87, 199, 202, 218, 231, 247; 194 has a single local
bridge, so removing it returns pre; network 27 already done in out/scen_k9abl_v20). scen_v20.py, K9_BUDGET 5, states 'K9o:<all bridged
stimulations except h>' for each bridged stimulation h (abl_e1_scen.txt), plus pre; K9o from out/scen_seq_e1_v20 (same local code).
Per bridge: contribution to the storage drop = dlog S(K9o) - dlog S(without h) (negative = the bridge lowers S) and to the onset gain =
dlog D_app(K9o) - dlog D_app(without h); medians over pairs as before. Key bridge: removing it loses >= 50 % of the network's onset gain or
of its storage drop. Bridge type (from the model geometry): S1-S3 link if the non-bridge segments touching the bridge piece's nodes include
both S1 and S3 zone segments (fault trace or damage zone); otherwise within-zone or background. Summary: share of key bridges that are S1-S3
links vs share among non-key bridges; network 27 bridges classified the same way. Output out/abl_e1_v20/ (runs), out/abl_e1_summary_v1.json.

## B. Structure and backbone of all 125 passing networks (pre' state)
Networks: out/scen_k9_v18 (13) and out/scen_e1_v24 (112), apertures b_pre. Per network:
- flow backbone from INJ1-1 and from INJ1-4 (steady flow to the 160 m edge, dfnhm.backbone.analyse): length of segments with |q|/Q >= 1e-3,
  channelling d_Q and L90, and the backbone length share in S1, S3 and background fractures;
- S3-S1 constriction: median pair bottleneck log T* (maximin, boreholes conduits) between the S3 intervals (inj1p3, inj1p4) and the S1
  intervals (inj1p1, inj1p2, inj1p5, inj2p1);
- sealed fracture length and damage-zone fracture length within 10 m of the six stimulated intervals.
Comparison: field-like (9) vs other (116): medians, Mann-Whitney p; Spearman with dlog S and dlog D_app (out/routes_v1.json).
Figure fig_structure_v1: strip plots of the metrics (field-like blue, 27 black) and pre' backbone maps for network 27, two field-like and two
other networks (closest to the median of each group in backbone length). Output out/structure_v1.json.
