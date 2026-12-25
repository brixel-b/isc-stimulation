"""Field test of the bottleneck-control hypothesis H-B (25 Dec 2026), as pre-registered in hb_field_prereg.md (tag hb-field-prereg-20261225).
usage (from dfnhm/examples/field_analysis/windows): python3 -I hb_field_v1.py -> out/hb_field_v1.json"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); D = os.path.join(EX, "out", "scen_gk9_v25", "v16u8")
OUT = os.path.join(EX, "out", "hb_field_v1.json"); assert not os.path.exists(OUT)
src = open(os.path.join(WD, "routes_v1.py")).read(); exec(src[src.index("class DSU"):src.index("rows = []")])
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; NP = 10000; RNG = np.random.default_rng(20261225)
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); KEY = [tuple(sorted((s, o))) for s, o in zip(O.source, O.obs)]
U = {}   # seed -> array over field pairs: 1 unlocked, 0 not, nan unavailable
for sd in SEEDS:
    Z = np.load(os.path.join(D, f"seg_{sd}.npz")); si, sj = Z["seg_i"].astype(int), Z["seg_j"].astype(int); n = int(max(si.max(), sj.max())) + 1; bh = Z["bh"].astype(bool)
    lt = lambda b: np.where(bh, 99.0, np.log10(float(Z["rho_g"]) * b ** 3 / (12 * float(Z["mu"]))))
    w0, w1 = lt(Z["b_pre"]), lt(Z["b_GK9o"]); br = ((np.log10(Z["b_K9o"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh
    node = {}
    for nm, (a, b) in zip([str(x) for x in Z["pairs"]], Z["pair_nodes"]): x, y = nm.split("|"); node[x] = int(a); node[y] = int(b)
    P = [(node[a], node[b]) if a in node and b in node else (0, 0) for a, b in KEY]; ok = np.array([a in node and b in node for a, b in KEY])
    B0, B1 = bott(forest(si, sj, w0, n), w0, P, n), bott(forest(si, sj, w1, n), w1, P, n); u = np.full(len(KEY), np.nan)
    for i, ((t0, _), (t1, p1)) in enumerate(zip(B0, B1)):
        if not ok[i] or p1 is None or not np.isfinite(t1): continue
        hasbr = any(br[e] for e in p1); rise = (not np.isfinite(t0)) or (t1 - t0 >= 0.5); u[i] = float(hasbr and rise)
    U[sd] = u
y = O.dlog_ton.values.astype(float); gained = (O.fld3.values == "gained").astype(float)
def Dnet(u, v):
    m = np.isfinite(u) & np.isfinite(v); a, b = v[m & (u == 1)], v[m & (u == 0)]
    return float(np.median(a) - np.median(b)) if len(a) >= 3 and len(b) >= 3 else np.nan
def prim(v): d = np.array([Dnet(U[s], v) for s in SEEDS]); return float(np.nanmean(d)), d
def sec1(v):
    f = np.nanmean(np.vstack([U[s] for s in SEEDS]), 0); m = np.isfinite(f) & np.isfinite(v); return float(spearmanr(f[m], v[m])[0])
def sec2(g):
    out = []
    for s in SEEDS:
        u = U[s]; m = np.isfinite(u)
        if (m & (g == 1)).sum() and (m & (g == 0)).sum(): out.append(u[m & (g == 1)].mean() - u[m & (g == 0)].mean())
    return float(np.mean(out))
D0, dn = prim(y); r0 = sec1(y); g0 = sec2(gained); d27 = Dnet(U[27], y)
pD = p1 = p2 = p27 = 0
for _ in range(NP):
    yp = RNG.permutation(y); gp = RNG.permutation(gained)
    pD += prim(yp)[0] >= D0; p1 += sec1(yp) >= r0; p2 += sec2(gp) >= g0; p27 += (Dnet(U[27], yp) >= d27) if np.isfinite(d27) else 0
el = np.isfinite(dn); res = dict(
    primary=dict(D_mean=D0, p=(pD + 1) / (NP + 1), D_per_network={str(s): (None if not np.isfinite(d) else d) for s, d in zip(SEEDS, dn)}, n_eligible=int(el.sum()), n_positive=int((dn[el] > 0).sum()),
                 supported=bool((pD + 1) / (NP + 1) < 0.05 and (dn[el] > 0).sum() >= np.ceil(2 / 3 * el.sum()))),
    sec1_unlock_fraction=dict(rho=r0, p=(p1 + 1) / (NP + 1)), sec2_added=dict(diff=g0, p=(p2 + 1) / (NP + 1)), sec3_net27=dict(D=d27, p=(p27 + 1) / (NP + 1) if np.isfinite(d27) else None),
    counts={str(s): dict(U=int(np.nansum(U[s] == 1)), N=int(np.nansum(U[s] == 0)), U_onset=int((np.isfinite(y) & (U[s] == 1)).sum()), N_onset=int((np.isfinite(y) & (U[s] == 0)).sum())) for s in SEEDS},
    pairs=[dict(source=s, obs=o, field_on=(None if not np.isfinite(v) else float(v)), fld3=c, U={str(sd): (None if not np.isfinite(U[sd][i]) else int(U[sd][i])) for sd in SEEDS}) for i, (s, o, v, c) in enumerate(zip(O.source, O.obs, y, O.fld3))])
json.dump(res, open(OUT, "x"), indent=1); print(json.dumps({k: v for k, v in res.items() if k not in ("pairs",)}, indent=1))
