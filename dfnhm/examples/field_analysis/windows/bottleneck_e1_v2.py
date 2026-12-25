"""v2: pair names in seg npz use "|", responses use ">" (v1 matched no responses; output empty of responses, kept).
Pair bottleneck change vs simulated pair response on the 9 field-like GK9o networks (25 Dec 2026; descriptive, post hoc;
definitions in the running log before computing). Replaces the v12-era scatter (v12_bottleneck panel a).
Per pair: bottleneck log T* on the widest path (maximum spanning forest, boreholes as conduits; helpers from routes_v1), pre' and GK9o.
Responses (r<seed>.json): Theis dlog D = dlogT - dlogS; onset dlog D_app = log10(t_on pre/t_on post), excluding both <= 20 s.
usage (from dfnhm/examples/field_analysis/windows): python3 bottleneck_e1_v2.py -> out/bottleneck_e1_v2.json"""
import os, json, numpy as np
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); D = os.path.join(EX, "out", "scen_gk9_v25", "v16u8")
OUT = os.path.join(EX, "out", "bottleneck_e1_v2.json"); assert not os.path.exists(OUT)
src = open(os.path.join(WD, "routes_v1.py")).read(); exec(src[src.index("class DSU"):src.index("rows = []")])
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; rows = []
for sd in SEEDS:
    Z = np.load(os.path.join(D, f"seg_{sd}.npz")); R = json.load(open(os.path.join(D, f"r{sd}.json"))); s0, s1 = R["states"]["pre"], R["states"]["GK9o"]
    si, sj = Z["seg_i"].astype(int), Z["seg_j"].astype(int); n = int(max(si.max(), sj.max())) + 1; bh = Z["bh"].astype(bool)
    lt = lambda b: np.where(bh, 99.0, np.log10(float(Z["rho_g"]) * b ** 3 / (12 * float(Z["mu"]))))
    w0, w1 = lt(Z["b_pre"]), lt(Z["b_GK9o"]); P = [tuple(x) for x in Z["pair_nodes"]]; names = [str(x).replace("|", ">") for x in Z["pairs"]]
    B0, B1 = bott(forest(si, sj, w0, n), w0, P, n), bott(forest(si, sj, w1, n), w1, P, n)
    for nm, (t0, _), (t1, _) in zip(names, B0, B1):
        if not (np.isfinite(t0) and np.isfinite(t1)): continue
        a, b = s0.get(nm, {}), s1.get(nm, {}); r = dict(seed=sd, pair=nm, dB=float(t1 - t0), B0=float(t0))
        if "logT" in a and "logT" in b: r["dD"] = float((b["logT"] - a["logT"]) - (b["logS"] - a["logS"]))
        u, v = a.get("ton_on"), b.get("ton_on")
        if u and v and np.isfinite(u) and np.isfinite(v) and u > 0 and v > 0 and not (u <= 20 and v <= 20): r["don"] = float(np.log10(u / v))
        rows.append(r)
st = {}
for k in ("dD", "don"):
    E = [r for r in rows if k in r]; x = np.array([r["dB"] for r in E]); y = np.array([r[k] for r in E])
    w = []
    for sd in SEEDS:
        m = np.array([r["seed"] == sd for r in E])
        if m.sum() > 4 and np.unique(x[m]).size > 1: w.append(spearmanr(x[m], y[m])[0])
    st[k] = dict(n=len(E), rho=float(spearmanr(x, y)[0]), p=float(spearmanr(x, y)[1]), rho_within_median=float(np.nanmedian(w)), rho_within=[float(v) for v in w],
                 frac_dB_gt_0p1=float(np.mean(x > 0.1)), med_y_dB_gt_0p5=float(np.median(y[x > 0.5])) if (x > 0.5).any() else None, med_y_dB_le_0p1=float(np.median(y[x <= 0.1])))
json.dump(dict(rows=rows, stats=st), open(OUT, "x"), indent=1); print(json.dumps(st, indent=1))
