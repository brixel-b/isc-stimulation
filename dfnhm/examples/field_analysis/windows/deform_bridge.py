"""deform_bridge (29 Dec 2026): pre-registered in deform_bridge_prereg.md (commit 43e35f86, written before this script).
Residual FBG strain (out/deform_v1) near the model bridges, with and without events. Units (HS, sensor) kept in residual.csv; sensors
projected into the model plane (site_geom.json c0, Vt; in-plane (u2, -u1) + SHIFT from the model's interval positions); bridge proximity B =
share of the 9 field-like networks with a bridged segment on a post-stimulation widest path of that HS within R of the sensor.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B deform_bridge.py -> out/deform_bridge/units.csv, summary.json"""
import os, sys, json, numpy as np, pandas as pd, networkx as nx
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OD = os.path.join(EX, "out", "deform_bridge"); os.makedirs(OD, exist_ok=True); FS = os.path.join(OD, "summary.json"); assert not os.path.exists(FS)
import p2n_core as C
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; RS = [1.0, 2.0, 3.0]; NPERM = 5000
G = json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json"), encoding="utf-8")); c0 = np.array(G["c0"]); V = np.array(G["Vt"])
SEN = pd.read_csv(os.path.join(EX, "out", "deform_v1", "sensors.csv")).set_index("sensor"); RES = pd.read_csv(os.path.join(EX, "out", "deform_v1", "residual.csv"))
RES = RES[RES.kept].copy()
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
BR = {}; EV = None; SHIFT = None
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zm = fw.Z; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); X = np.asarray(net.nodes); mid = 0.5 * (X[si] + X[sj])
    if SHIFT is None:
        sh = np.array([np.asarray(Zm.XY[k]) - np.asarray(G["intervals"][k]) for k in G["intervals"] if k in Zm.XY]); assert np.ptp(sh, axis=0).max() < 1e-9; SHIFT = sh[0]
        EV = {h: np.asarray(v, float).reshape(-1, 2) for h, v in Zm.EV.items()}
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(si, Z["seg_i"]); bh = np.asarray(fw.S["bh"], bool)
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    T = fw.m.fluid.rho_g * Z["b_GK9o2m"] ** 3 / (12 * fw.m.fluid.mu); br = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh
    Gr = nx.Graph()
    for e in np.flatnonzero(T >= 1e-14):
        a, b = int(si[e]), int(sj[e])
        if a != b and (not Gr.has_edge(a, b) or T[e] > Gr[a][b]["T"]): Gr.add_edge(a, b, T=float(T[e]), seg=int(e))
    Tm = nx.maximum_spanning_tree(Gr, weight="T")
    for hs, kv in R["k9"].items():
        if not kv.get("target"): continue
        s, t = int(net.wells[fw.Z.INJ[hs]]), int(net.wells[kv["target"]]); p = nx.shortest_path(Tm, s, t)
        es = np.array([Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]); eb = es[br[es]]
        BR.setdefault((hs, sd), []).append(mid[eb])
    print(sd, "done", flush=True)
BR = {k: np.vstack(v) if len(v) else np.zeros((0, 2)) for k, v in BR.items()}
P3 = SEN[["x", "y", "z"]].values - c0; U = P3 @ V[:2].T; SEN["px"], SEN["py"] = U[:, 1] + SHIFT[0], -U[:, 0] + SHIFT[1]; SEN["off"] = P3 @ V[2]
rows = []
for _, r in RES.iterrows():
    s = SEN.loc[r.sensor]; q = np.array([s.px, s.py]); rec = dict(hs=r.hs, sensor=r.sensor, dist=r.dist, d_eps=r.d_eps, abs_eps=abs(r.d_eps), off=float(s.off), px=float(s.px), py=float(s.py))
    for R_ in RS:
        hits = [bool(len(BR.get((r.hs, sd), [])) and np.min(np.linalg.norm(BR[(r.hs, sd)] - q, axis=1)) <= R_) for sd in SEEDS]
        ev = EV.get(r.hs, np.zeros((0, 2))); rec[f"B_{R_:g}"] = float(np.mean(hits)); rec[f"nev_{R_:g}"] = int((np.linalg.norm(ev - q, axis=1) <= R_).sum()) if len(ev) else 0
    rows.append(rec)
D = pd.DataFrame(rows); D["stratum"] = D.hs + "_" + (D.dist // 5).astype(int).astype(str); D.to_csv(os.path.join(OD, "units.csv"), index=False, encoding="utf-8")
rng = np.random.default_rng(20261229)


def test(d, R_):
    b = d[f"B_{R_:g}"]; d = d[(b >= 0.5) | (b == 0)].copy(); near = (d[f"B_{R_:g}"] >= 0.5).values; y = d.abs_eps.values; st = d.stratum.values
    out = dict(n_near=int(near.sum()), n_far=int((~near).sum()))
    if near.sum() == 0 or (~near).sum() == 0: return dict(out, verdict="NOT DETERMINABLE")
    obs = float(np.median(y[near]) - np.median(y[~near])); idx = [np.flatnonzero(st == k) for k in np.unique(st)]; null = np.empty(NPERM)
    for i in range(NPERM):
        yp = y.copy()
        for g in idx: yp[g] = y[rng.permutation(g)]
        null[i] = np.median(yp[near]) - np.median(yp[~near])
    p = float((1 + np.sum(null >= obs)) / (NPERM + 1))
    v = "UNDERPOWERED" if near.sum() < 10 else ("SUPPORTED" if obs > 0 and p < 0.05 else "NOT SUPPORTED")
    sgn = d[near].d_eps
    return dict(out, median_near=float(np.median(y[near])), median_far=float(np.median(y[~near])), diff=obs, p=p, verdict=v,
                near_frac_extension=float(np.mean(sgn > 0)), near_by_hs=d[near].hs.value_counts().to_dict())


S = {}
for label, base in (("primary_off5", D[D.off.abs() <= 5]), ("no_offplane_cut", D)):
    for R_ in RS:
        S[f"{label}_R{R_:g}"] = dict(D1=test(base, R_), D2=test(base[base[f"nev_{R_:g}"] == 0], R_))
S["n_units"] = int(len(D)); S["n_units_off5"] = int((D.off.abs() <= 5).sum())
json.dump(S, open(FS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
