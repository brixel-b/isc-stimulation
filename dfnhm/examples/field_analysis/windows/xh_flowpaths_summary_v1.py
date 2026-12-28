"""xh_flowpaths_summary_v1 (28 Dec 2026, DESCRIPTIVE): table of the xh_flowpaths_v1 metrics per network x source (pre -> post).
Pair metrics are medians over the other 16 borehole intervals; d_bottleneck uses pairs with finite values (boreholes conduits).
usage (from dfnhm/examples/field_analysis/windows): python3 xh_flowpaths_summary_v1.py -> out/xh_flowpaths_v1/summary_v1.csv"""
import os, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(WD, "..", "..", "out", "xh_flowpaths_v1"); OF = os.path.join(D, "summary_v1.csv"); assert not os.path.exists(OF)
rows = []
for sd in (27, 202, 194):
    R = json.load(open(os.path.join(D, f"s{sd}.json"), encoding="utf-8"))["sources"]
    for src in ("inj1p4", "inj1p1"):
        a, b, c = R[src]["pre"], R[src]["post"], R[src]["change"]; P0, P1 = a["pairs"], b["pairs"]
        dbt = [P1[o]["bottleneck_logT"] - P0[o]["bottleneck_logT"] for o in P0 if np.isfinite(P0[o]["bottleneck_logT"]) and np.isfinite(P1[o]["bottleneck_logT"])]
        dC = [P1[o]["logC"] - P0[o]["logC"] for o in P0 if np.isfinite(P0[o]["logC"]) and np.isfinite(P1[o]["logC"])]
        r = dict(network=sd, source=src)
        for k in ("d_Q", "L90", "L_flow", "n_frac_flow", "inv_binding_logT", "inv_binding_r"): r[f"{k}_pre"], r[f"{k}_post"] = a[k], b[k]
        for z in ("S1", "S3", "bg", "bridge"): r[f"share_{z}_pre"], r[f"share_{z}_post"] = a["share"][z], b["share"][z]
        r.update(jaccard_backbone=c["jaccard_backbone"], flow_overlap=c["flow_overlap"], backbone_len_new=c["backbone_len_new"], backbone_len_lost=c["backbone_len_lost"],
                 med_d_bottleneck=float(np.median(dbt)), n_pairs_bottleneck_up05=int(np.sum(np.array(dbt) >= 0.5)), med_dlogC=float(np.median(dC)),
                 n_binding_bridge_post=int(sum(P1[o]["binding_is_bridge"] for o in P1)),
                 n_reached_pre=int(sum(P0[o]["inv_step"] >= 0 for o in P0)), n_reached_post=int(sum(P1[o]["inv_step"] >= 0 for o in P1)))
        rows.append(r)
T = pd.DataFrame(rows); T.to_csv(OF, index=False, encoding="utf-8"); pd.set_option("display.width", 250)
print(T.round(3).T.to_string())
