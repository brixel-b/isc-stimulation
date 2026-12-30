"""barrier_diag_v1 (31 Dec 2026, DESCRIPTIVE diagnostic after barrier_v1 failed in all 4 networks): along the widest INJ1-1 -> PRP3-1 path in
pre, why each segment was excluded (borehole, changed by a stimulation step, protected by a January-responding pair's widest path),
and which responding pairs share the path. usage: python3 -I -B barrier_diag_v1.py -> out/barrier_v1/diag.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); FN = os.path.join(EX, "out", "barrier_v1", "diag.json"); assert not os.path.exists(FN)
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); WP = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8")
CLS = {(r.source, r.obs): r.pre_class for r in WP.itertuples()}; STEPS = ["after_HS2", "after_HS4", "after_HS5", "after_HS3", "after_HS8", "after_HS1"]; res = {}
for sd in (27, 199, 218, 247):
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu; rg = fw.m.fluid.rho_g; b_pre = Zs["b_pre"]
    changed = np.zeros(len(si), bool)
    for k in STEPS: changed |= ~np.isclose(Zs[f"b_{k}"], b_pre, rtol=0, atol=0)
    for h in ("HS2", "HS4", "HS5", "HS3", "HS8", "HS1"): changed |= np.asarray(Zs[f"newbr_{h}"], bool)
    lT = np.log10(rg * b_pre ** 3 / (12 * mu)); w = np.where(bh, lT.max() + 5, lT); L = np.linalg.norm(X[si] - X[sj], axis=1)
    o = np.lexsort((np.arange(len(w)), -np.round(w, 9))); par = np.arange(n); adj = [[] for _ in range(n)]
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in o:
        u, v = f(si[e]), f(sj[e])
        if u == v: continue
        par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
    def path(a, b):
        prev = {a: (-1, -1)}; st = [a]
        while st:
            x = st.pop()
            for y, e in adj[x]:
                if y not in prev: prev[y] = (x, e); st.append(y)
        if b not in prev: return []
        es = []; x = b
        while x != a: x, e = prev[x]; es.append(e)
        return es
    P0 = path(int(net.wells["inj1p1"]), int(net.wells["prp3p1"])); share = {}
    prot_by = {e: [] for e in P0}
    for (s_, ob) in M.pairs:
        if CLS.get((s_, ob)) == "RESPONDS":
            ps = set(path(int(net.wells[s_]), int(net.wells[ob])))
            for e in P0:
                if e in ps: prot_by[e].append(f"{s_}>{ob}")
    cat = lambda e: "borehole" if bh[e] else ("changed" if changed[e] else ("protected" if prot_by[e] else "free"))
    cats = [cat(e) for e in P0]; nonb = [e for e in P0 if not bh[e]]
    least = sorted(nonb, key=lambda e: lT[e])[:5]
    res[sd] = dict(n_path=len(P0), length_m=float(L[P0].sum()), counts={c: cats.count(c) for c in set(cats)}, length_by_cat={c: float(sum(L[e] for e, cc in zip(P0, cats) if cc == c)) for c in set(cats)},
                   n_pairs_sharing=len({p for e in P0 for p in prot_by[e]}), pairs_sharing=sorted({p for e in P0 for p in prot_by[e]}),
                   weakest=[dict(seg=int(e), logT=float(lT[e]), cat=cat(e), n_pairs=len(prot_by[e]), pairs=prot_by[e][:6]) for e in least])
    print(sd, res[sd]["counts"], {k: round(v, 1) for k, v in res[sd]["length_by_cat"].items()}, "pairs sharing", res[sd]["n_pairs_sharing"]); print("  weakest", res[sd]["weakest"], flush=True)
json.dump(res, open(FN, "x", encoding="utf-8"), indent=1, default=float)
