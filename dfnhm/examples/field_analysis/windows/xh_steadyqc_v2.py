"""xh_steadyqc_v2 (30 Dec 2026, DESCRIPTIVE QC; = v1 with steady_refined_v2 (Jacobi scaling; gate 1e-8), v1 never ran; amendment Bernard 15:50): re-solves the radial steady fields of xh_flowpaths_v2
(v16u9, networks 27, 218, 199, five sources, pre' and GK9o2m) with steady_refined_v2, gates them with the amended steady QC, and reports
the largest difference of the flow share |q|/Q against the stored a_<source>_<state> arrays (boreholes excluded), and the number of
segments that cross the 1e-4 map floor. The dipole conductances (logC) of xh_flowpaths_v2 are not re-checked here.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B xh_steadyqc_v2.py -> out/xh_steadyqc_v2.json"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); FN = os.path.join(EX, "out", "xh_steadyqc_v2.json"); assert not os.path.exists(FN)
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C, steady_refined_v2 as SR
from dfnhm import qc as QC
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
res = dict(kind="QC (descriptive)", cases={}); qcs = []
for sd in (27, 218, 199):
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes)
    lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
    Z = np.load(os.path.join(EX, "out", "xh_flowpaths_v2", f"v16u9_s{sd}.npz")); bh = Z["bh"]; mu = fw.m.fluid.mu
    for st, key in (("pre", "b_pre"), ("post", "b_post")):
        T = Z[key] ** 3 / (12 * mu)
        for src in ("inj1p1", "inj1p4", "inj2p4", "inj1p2", "prp1p1"):
            p, q, Q, live, c = SR.radial(net, T, int(net.wells[src]), edge); a = np.abs(q) / abs(Q); a[~live] = 0; a[bh] = 0
            a0 = Z[f"a_{src}_{st}"].copy(); a0[bh] = 0; d = np.abs(a - a0)
            cross = int(((a >= 1e-4) != (a0 >= 1e-4)).sum())
            res["cases"][f"{sd}_{src}_{st}"] = dict(max_share_diff=float(d.max()), **{"n_cross_1e-4": cross}, **c); qcs.append(c)
            print(sd, src, st, "max diff %.1e" % d.max(), "cross", cross, "cw %.1e imb %.1e ok %s" % (c["rel_residual"], c["max_imbalance_over_Q"], c["ok"]), flush=True)
res["gate"] = QC.gate(*qcs) and True; res["max_share_diff"] = max(v["max_share_diff"] for v in res["cases"].values())
res["n_cross_total"] = sum(v["n_cross_1e-4"] for v in res["cases"].values()); res["settings"] = QC.settings()
json.dump(res, open(FN, "x", encoding="utf-8"), indent=1, default=float); print("max share diff", res["max_share_diff"], "segments crossing 1e-4:", res["n_cross_total"])
