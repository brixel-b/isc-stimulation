"""connectivity_seq_v1 (30 Dec 2026, DESCRIPTIVE; Bernard 15:45 "plot showing the evolution of connectivity for each network").
Inter-well connectivity of the step states of the v16u9 reference (out/scen_gk9_v29_seq: pre' and after each stimulation in field
order) for the networks that have step states (27, 218, 199). Defined before running:
 - for every unordered pair of packed intervals (inj*, prp*), the widest-path bottleneck log10 T (tie-robust maximum spanning tree on
   log T with boreholes as conduits, as critbond_tr_v2 / seq_flowpaths_v3); summaries per state: median and quartiles over pairs, and the
   bottleneck change of every pair against pre';
 - pairs whose bottleneck lies on a fault core (S1/S3 zone labels of the bottleneck segment) vs elsewhere;
 - the number of field pairs whose model onset is earlier than pre' by > 0.1 log10 units (from out/seq_flowpaths_v3, same definition);
 - cumulative bridge length and length of locally opened segments (log10 aperture rise > 0.1 against pre', bridges excluded).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B connectivity_seq_v1.py -> out/connectivity_seq_v1.json"""
import os, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); FN = os.path.join(EX, "out", "connectivity_seq_v1.json"); assert not os.path.exists(FN)
RG_MU = 9810.0 / 12e-3
res = dict(kind="DESCRIPTIVE", networks={})
for sd in (27, 218, 199):
    G = np.load(os.path.join(EX, "out", "xh_flowpaths_v2", f"v16u9_s{sd}.npz")); X = G["X"]; si, sj = G["si"], G["sj"]; bh = G["bh"]; zc = G["zcat"]; n = len(X)
    L = np.hypot(*(X[si] - X[sj]).T[:2]) if X.shape[1] == 2 else np.linalg.norm(X[si] - X[sj], axis=1)
    Zs = np.load(os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si)
    assert float(Zs["rho_g"]) == 9810.0 and float(Zs["mu"]) == 1e-3
    R = json.load(open(os.path.join(EX, "out", "seq_flowpaths_v3", f"s{sd}.json"), encoding="utf-8")); order = R["order"]
    W = [str(w) for w in G["well_names"]]; WN = [int(k) for k in G["well_nodes"]]; P = [(a, b) for a in range(len(W)) for b in range(a + 1, len(W))]
    def bottlenecks(b):
        lT = np.log10(RG_MU * b ** 3); lT = np.where(bh, lT.max() + 5, lT)
        o = np.lexsort((np.arange(len(lT)), -np.round(lT, 9))); par = np.arange(n); adj = [[] for _ in range(n)]
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for e in o:
            u, v = f(si[e]), f(sj[e])
            if u == v: continue
            par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
        out = []
        for a, c in P:
            s0, t = WN[a], WN[c]; prev = {s0: (-1, -1)}; st = [s0]
            while st:
                x = st.pop()
                for y, e in adj[x]:
                    if y not in prev: prev[y] = (x, e); st.append(y)
            es = []; x = t
            while x != s0: x, e = prev[x]; es.append(e)
            es = [e for e in es if not bh[e]]
            k = min(es, key=lambda e: (round(lT[e], 9), e)) if es else -1
            out.append((float(lT[k]) if k >= 0 else np.inf, k))
        return out
    states = ["pre"] + [f"after_{h}" for h in order]; recs = []; bridges = np.zeros(len(si), bool); B0 = None
    for nm in states:
        b = Zs[f"b_{nm}"]; bt = bottlenecks(b); v = np.array([x for x, _ in bt]); fin = np.isfinite(v)
        if nm != "pre": bridges |= np.asarray(Zs[f"newbr_{nm[6:]}"], bool) & ~bh
        opened = ((np.log10(b) - np.log10(Zs["b_pre"])) > 0.1) & ~bridges & ~bh
        core = np.array([k >= 0 and str(zc[k]) in ("S1", "S3") for _, k in bt])
        if B0 is None: B0 = v
        dv = v - B0; ok = np.isfinite(dv)
        earlier = 0 if nm == "pre" else sum(1 for r_ in R["steps"][nm]["responses"].values() if r_["gain"] is not None and r_["gain"] > 0.1)
        recs.append(dict(state=nm, median_logT=float(np.median(v[fin])), q25=float(np.percentile(v[fin], 25)), q75=float(np.percentile(v[fin], 75)),
                         n_pairs=len(v), share_core=float(core.mean()), d_median=float(np.median(dv[ok])), share_raised=float((dv[ok] > 0.1).mean()),
                         n_field_pairs_earlier=int(earlier), bridge_len=float(L[bridges].sum()), opened_len=float(L[opened].sum())))
        print(sd, nm, {k: round(x, 3) if isinstance(x, float) else x for k, x in recs[-1].items() if k != "state"}, flush=True)
    res["networks"][str(sd)] = recs
res["field_pairs_earlier"] = sum(1 for g in R["field"].values() if g > 0.1); res["wells"] = W
json.dump(res, open(FN, "x", encoding="utf-8"), indent=1)
