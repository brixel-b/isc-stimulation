"""Parallel-route check (25 Dec 2026, descriptive; definitions in the running log before running). For every passing network with K9o
apertures (out/scen_k9_v18: 13, out/scen_e1_v24: 112): bridge pieces (connected components of segments whose aperture rises > 0.3 log),
pairs unlocked by K9o (bottleneck log T* up >= 0.5 log; boreholes conduits), the bridge pieces on each unlocked pair's widest K9o path
(maximum spanning forest), N_unlocked and N_routes (distinct pieces used); responses dlog T, dlog S, onset dlog D_app (medians, final vs pre).
usage (from dfnhm/examples/field_analysis/windows): python3 routes_v1.py -> out/routes_v1.json"""
import os, json, glob, numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTF = os.path.join(EX, "out", "routes_v1.json"); assert not os.path.exists(OUTF)
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
def resp(r):
    p0, st = r["states"]["pre"], r["states"]["K9o"]; c = [p for p in p0 if "logT" in p0[p] and "logT" in st.get(p, {})]
    t = np.array([st[p]["logT"] - p0[p]["logT"] for p in c]); s = np.array([st[p]["logS"] - p0[p]["logS"] for p in c]); on = []
    for p in FO:
        a, b = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
        if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): on.append(np.log10(a / b))
    return (float(np.median(t)) if len(t) else np.nan, float(np.median(s)) if len(s) else np.nan, float(np.median(on)) if on else np.nan)
class DSU:
    def __init__(s, n): s.p = np.arange(n)
    def f(s, x):
        r = x
        while s.p[r] != r: r = s.p[r]
        while s.p[x] != r: s.p[x], x = r, s.p[x]
        return r
def forest(si, sj, w, n):
    """maximum spanning forest: returns adjacency lists of (neighbour, segment)"""
    d = DSU(n); adj = {}
    for e in np.argsort(-w, kind="stable"):
        a, b = d.f(si[e]), d.f(sj[e])
        if a == b: continue
        d.p[a] = b; adj.setdefault(si[e], []).append((sj[e], e)); adj.setdefault(sj[e], []).append((si[e], e))
    return adj
def root(adj, n):
    par = np.full(n, -1); pe = np.full(n, -1); dep = np.zeros(n, int); seen = np.zeros(n, bool)
    for r0 in list(adj):
        if seen[r0]: continue
        seen[r0] = True; q = [r0]
        while q:
            x = q.pop()
            for y, e in adj[x]:
                if not seen[y]: seen[y] = True; par[y] = x; pe[y] = e; dep[y] = dep[x] + 1; q.append(y)
    return par, pe, dep
def tpath(R, u, v):
    par, pe, dep = R; out = []
    while dep[u] > dep[v]: out.append(pe[u]); u = par[u]
    while dep[v] > dep[u]: out.append(pe[v]); v = par[v]
    while u != v:
        if par[u] < 0 or par[v] < 0: return None
        out.append(pe[u]); out.append(pe[v]); u, v = par[u], par[v]
    return out
def bott(adj, w, pairs, n):
    R = root(adj, n); res = []
    for u, v in pairs:
        p = tpath(R, u, v); res.append((min([w[e] for e in p], default=np.inf) if p is not None else np.nan, p))
    return res
rows = []
for ens, d in (("first", os.path.join(EX, "out", "scen_k9_v18", "v16u8")), ("E1", os.path.join(EX, "out", "scen_e1_v24", "v16u8"))):
    for fz in sorted(glob.glob(os.path.join(d, "seg_*.npz"))):
        sd = int(os.path.basename(fz)[4:-4]); Z = np.load(fz); r = json.load(open(os.path.join(d, f"r{sd}.json")))
        if not r.get("passes", True): continue
        si, sj = Z["seg_i"].astype(int), Z["seg_j"].astype(int); n = int(max(si.max(), sj.max())) + 1; bh = Z["bh"].astype(bool)
        lt = lambda b: np.where(bh, 99.0, np.log10(float(Z["rho_g"]) * b ** 3 / (12 * float(Z["mu"]))))
        w0, w1 = lt(Z["b_pre"]), lt(Z["b_K9o"])
        br = ((np.log10(Z["b_K9o"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh
        # bridge pieces
        d_ = DSU(n); bi = np.where(br)[0]
        for e in bi: d_.p[d_.f(si[e])] = d_.f(sj[e])
        piece = {e: int(d_.f(si[e])) for e in bi}
        P = [tuple(x) for x in Z["pair_nodes"]]; A0, A1 = forest(si, sj, w0, n), forest(si, sj, w1, n)
        b0, b1 = bott(A0, w0, P, n), bott(A1, w1, P, n); used, sole, nun = set(), set(), 0
        for (t0, _), (t1, p1) in zip(b0, b1):
            if p1 is None or not np.isfinite(t1): continue
            if (not np.isfinite(t0)) or t1 - t0 >= 0.5:
                nun += 1; pcs = {piece[e] for e in p1 if e in piece}; used |= pcs
                if len(pcs) == 1: sole |= pcs
        dT, dS, dA = resp(r); fl = bool(dA > 0.02 and dS < -0.02) if np.isfinite(dA) and np.isfinite(dS) else False
        rows.append(dict(ens=ens, seed=sd, n_pieces=len(set(piece.values())), bridge_len=float(r["seal"].get("k9_length", np.nan)), n_unlocked=nun, n_routes=len(used), n_routes_sole=len(sole),
                         dT=dT, dS=dS, dDapp=dA, field_like=fl))
        print(ens, sd, rows[-1]["n_pieces"], nun, len(used), len(sole), np.round([dT, dS, dA], 3), fl, flush=True)
T = pd.DataFrame(rows); out = dict(n=len(T), networks=rows, tests={})
for m in ("n_routes", "n_routes_sole", "n_unlocked", "n_pieces", "bridge_len"):
    t_ = {}
    for y in ("dS", "dDapp", "dT"):
        ok = np.isfinite(T[y]); rho, p = spearmanr(T[m][ok], T[y][ok]); t_[y] = dict(rho=float(rho), p=float(p))
    a, b = T[m][T.field_like], T[m][~T.field_like]; t_["field_like_median"] = float(a.median()); t_["other_median"] = float(b.median()); t_["mw_p"] = float(mannwhitneyu(a, b).pvalue)
    t_["rank_27"] = int((T[m] > float(T[m][(T.ens == "first") & (T.seed == 27)].iloc[0])).sum()) + 1
    out["tests"][m] = t_; print(m, {k: (round(v["rho"], 2), round(v["p"], 4)) if isinstance(v, dict) else v for k, v in t_.items()})
print("field-like:", int(T.field_like.sum()), "of", len(T)); json.dump(out, open(OUTF, "x"), indent=1)
