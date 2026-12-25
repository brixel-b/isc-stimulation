"""Field checks 4a/4b (25 Dec 2026, descriptive; definitions in the running log before running): seismicity near the network-27 bridge pieces
and contact of the HS3 and HS4 clouds, in model-section coordinates (projection as p2m_metrics.projected_events, |out-of-plane| <= 5 m).
usage (from dfnhm/examples/field_analysis/windows): python3 field_bridges_v1.py -> out/field_bridges_v1.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTF = os.path.join(EX, "out", "field_bridges_v1.json"); assert not os.path.exists(OUTF)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160); M = C.Model(I, 27); fw = M.fw; net = fw.m.net; Z = fw.Z
G = Z.G; c0, Vt = np.array(G["c0"]), np.array(G["Vt"])
E = pd.read_csv(os.path.join(ROOT, "data", "seismic_catalogue_viewer.csv")); P = E[["x", "y", "z"]].values
oop = np.abs((P - c0) @ Vt[2]); xy = Z._pr(P) + Z.SHIFT; E["X"], E["Y"], E["oop"] = xy[:, 0], xy[:, 1], oop; E = E[E.oop <= 5.0].copy()
E["half"] = E.groupby("hs").t_min.transform(lambda t: np.where(t <= t.median(), 1, 2))
def dseg(p, a, b):
    t = b - a; u = np.clip(((p - a) @ t) / (t @ t), 0, 1); return np.linalg.norm(p - (a + u[:, None] * t), axis=1)
B = json.load(open(os.path.join(EX, "out", "bridges27_v1.json")))["pieces"]
X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); fid = np.asarray(net.seg_fid); seal = np.asarray(net.fr.sealed, bool)[fid]
EV = E[["X", "Y"]].values; out = dict(n_events_projected=int(len(E)), pieces=[])
for p in B:
    a, b = np.array(p["xy"][:2]), np.array(p["xy"][2:]); near = dseg(EV, a, b) <= 1.5; L = np.linalg.norm(b - a)
    hs = p["stim"]; ctr = Z.XY[Z.INJ[hs]]
    cand = np.where(seal & (np.linalg.norm(0.5 * (X[si] + X[sj]) - ctr, axis=1) <= Z.R90[hs]))[0]   # null: sealed segments within R90, extended to the piece length
    nulls = []
    for k in cand:
        m_ = 0.5 * (X[si[k]] + X[sj[k]]); t_ = X[sj[k]] - X[si[k]]; t_ = t_ / max(np.linalg.norm(t_), 1e-9)
        nulls.append(int((dseg(EV, m_ - 0.5 * L * t_, m_ + 0.5 * L * t_) <= 1.5).sum()))
    by = E[near].groupby(["hs", "half"]).size().to_dict()
    out["pieces"].append(dict(stim=hs, fid=p["fid"], length=L, n_near=int(near.sum()), pct_vs_sealed_null=float(np.mean(np.array(nulls) < near.sum()) * 100) if nulls else None,
                              null_median=float(np.median(nulls)) if nulls else None, n_null=len(nulls), by_stim_half={f"{k[0]}_{k[1]}": int(v) for k, v in by.items()}))
    print(hs, p["fid"], "L %.1f" % L, "events within 1.5 m:", int(near.sum()), "| null median", out["pieces"][-1]["null_median"], "pct", out["pieces"][-1]["pct_vs_sealed_null"], "|", out["pieces"][-1]["by_stim_half"])
e3, e4 = E[E.hs == "HS3"][["X", "Y"]].values, E[E.hs == "HS4"][["X", "Y"]].values
D = np.linalg.norm(e3[:, None, :] - e4[None, :, :], axis=2); out["hs3_hs4"] = dict(n3=len(e3), n4=len(e4), min_dist=float(D.min()), share_hs3_within_2m_of_hs4=float(np.mean(D.min(1) <= 2.0)))
print("HS3-HS4 clouds:", out["hs3_hs4"]); json.dump(out, open(OUTF, "x"), indent=1)
