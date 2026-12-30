"""critpath_prepost_v1 (30 Dec 2026, DESCRIPTIVE; plan "Flow paths, critical paths, seismicity and step-by-step states on the v16u9
reference", approved 13:10): critical-path metrics of every field pair (out/windows/pairs.csv, all source-observer pairs) before (pre')
and after stimulation (GK9o2m), 9 networks, v16u9 reference (sitesec_v17 + LINK_FILE, out/scen_gk9_v29_link).
Graph and tie-robust rule as critbond_tr_v2 (T >= 1e-14; parallel edges and Kruskal by (round(log10 T, 9), -segment id); bottleneck =
smallest (round(log10 T, 9), id) on the tree path). Per pair and state: bottleneck log T (= the invasion-percolation binding value to the
observer: the minimax path), critical-bond type, widest-path length, by-pass drop (bottleneck minus the widest-path value with the
critical bond removed; inf = cut edge). Before -> after: bottleneck change; fate of the pre critical bond (OPENED: still on the after
path and its log T rose > 0.3; BY-PASSED: not on the after path; UNCHANGED otherwise); whether a K9o2 bridge (log b rise > 0.3, not
borehole) lies on the after path; pairs connected only after.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B critpath_prepost_v1.py -> out/critpath_prepost_v1/pairs.csv, summary.json"""
import os, sys, json, heapq, hashlib, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
ENV = dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")); os.environ.update(ENV)
OUT = os.path.join(EX, "out", "critpath_prepost_v1"); os.makedirs(OUT, exist_ok=True); F_P, F_S = os.path.join(OUT, "pairs.csv"), os.path.join(OUT, "summary.json")
for f in (F_P, F_S): assert not os.path.exists(f), f
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM
CAP = {}; _bd = CM.build
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; TMIN = 1e-14; LONG = 8.0
WP = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8"); PAIRS = list(zip(WP.source, WP.obs))

def find(par, x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
def tree(lr, si, sj, ok):
    best = {}
    for e in np.flatnonzero(ok):
        a, b = int(si[e]), int(sj[e])
        if a == b: continue
        k = (a, b) if a < b else (b, a); cand = (lr[e], -int(e))
        if k not in best or cand > best[k][0]: best[k] = (cand, int(e))
    par, adj = {}, {}
    for key, e, (a, b) in sorted(((key, e, k) for k, (key, e) in best.items()), reverse=True):
        par.setdefault(a, a); par.setdefault(b, b); ra, rb = find(par, a), find(par, b)
        if ra != rb: par[ra] = rb; adj.setdefault(a, []).append((b, e)); adj.setdefault(b, []).append((a, e))
    return par, adj
def tpath(par, adj, s, t):
    if s not in par or t not in par or find(par, s) != find(par, t): return None
    prev = {s: (None, None)}; st = [s]
    while st:
        u = st.pop()
        if u == t: break
        for v, e in adj.get(u, ()):
            if v not in prev: prev[v] = (u, e); st.append(v)
    es = []; u = t
    while prev[u][0] is not None: es.append(prev[u][1]); u = prev[u][0]
    return es
def widest_value(madj, lw, s, t, skip):
    best = {s: np.inf}; h = [(-np.inf, s)]
    while h:
        w, u = heapq.heappop(h); w = -w
        if u == t: return w
        if w < best.get(u, -np.inf): continue
        for v, e in madj.get(u, ()):
            if e == skip: continue
            nw = min(w, lw[e])
            if nw > best.get(v, -np.inf): best[v] = nw; heapq.heappush(h, (-nw, v))
    return -np.inf

rows = []
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert fw.Z.__name__ == "sitesec_v17"
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v29_link", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj)
    pop = CAP["pop"]; fid = np.asarray(net.seg_fid); flen = np.asarray(net.fr.length, float); slen = np.asarray(net.seg_len, float); bh = np.asarray(Z["bh"], bool)
    rg, mu = float(Z["rho_g"]), float(Z["mu"]); bridged = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh
    def typ(e):
        p = str(pop[fid[e]]); return ("background-long" if flen[fid[e]] >= LONG else "background-short") if p == "background" else p
    ST = {}
    for st, b in (("pre", Z["b_pre"]), ("post", Z["b_GK9o2m"])):
        T = rg * b ** 3 / (12 * mu); lr = np.round(np.log10(np.maximum(T, 1e-300)), 9); ok = T >= TMIN; par, adj = tree(lr, si, sj, ok)
        madj = {}
        for e in np.flatnonzero(ok):
            a, c = int(si[e]), int(sj[e])
            if a != c: madj.setdefault(a, []).append((c, int(e))); madj.setdefault(c, []).append((a, int(e)))
        ST[st] = (lr, par, adj, madj)
    for s_name, o_name in PAIRS:
        if s_name not in net.wells or o_name not in net.wells: continue
        s, t = int(net.wells[s_name]), int(net.wells[o_name]); rec = dict(seed=sd, source=s_name, obs=o_name); paths = {}
        for st in ("pre", "post"):
            lr, par, adj, madj = ST[st]; es = tpath(par, adj, s, t); paths[st] = es
            if es is None: rec[f"{st}_connected"] = False; continue
            k = min(es, key=lambda e: (lr[e], e)); wr = widest_value(madj, lr, s, t, k)
            rec.update({f"{st}_connected": True, f"{st}_bottleneck_logT": float(lr[k]), f"{st}_crit_seg": int(k), f"{st}_crit_type": typ(k),
                        f"{st}_path_len": float(slen[es].sum()), f"{st}_bypass_drop": float(lr[k] - wr) if np.isfinite(wr) else np.inf, f"{st}_cut": not np.isfinite(wr)})
        if rec.get("pre_connected") and rec.get("post_connected"):
            k0 = rec["pre_crit_seg"]; lr1 = ST["post"][0]; lr0 = ST["pre"][0]
            fate = "BY-PASSED" if k0 not in paths["post"] else ("OPENED" if lr1[k0] - lr0[k0] > 0.3 else "UNCHANGED")
            rec.update(d_bottleneck=rec["post_bottleneck_logT"] - rec["pre_bottleneck_logT"], fate=fate)
        elif rec.get("post_connected"): rec["fate"] = "CONNECTED AFTER"
        if rec.get("post_connected"): rec["bridge_on_post_path"] = bool(bridged[paths["post"]].any())
        rows.append(rec)
    print(sd, "done", flush=True)
D = pd.DataFrame(rows); D.to_csv(F_P, index=False, encoding="utf-8")
B = D[D.pre_connected.fillna(False).astype(bool) & D.post_connected.fillna(False).astype(bool)]
def q(x): x = pd.to_numeric(x, errors="coerce").replace([np.inf, -np.inf], np.nan).dropna(); return dict(n=int(len(x)), median=float(x.median()) if len(x) else None, q25=float(x.quantile(.25)) if len(x) else None, q75=float(x.quantile(.75)) if len(x) else None)
S = dict(kind="DESCRIPTIVE", n_pair_networks=int(len(D)), n_connected_both=int(len(B)), n_connected_after_only=int((D.fate == "CONNECTED AFTER").sum()),
         fate={k: int(v) for k, v in D.fate.value_counts().items()}, d_bottleneck=q(B.d_bottleneck), d_path_len=q(B.post_path_len - B.pre_path_len),
         cut_share=dict(pre=float(B.pre_cut.astype(bool).mean()), post=float(B.post_cut.astype(bool).mean())),
         bypass_drop=dict(pre=q(B.pre_bypass_drop), post=q(B.post_bypass_drop)), bridge_on_post_path_share=float(D.bridge_on_post_path.dropna().astype(bool).mean()),
         crit_type=dict(pre={k: int(v) for k, v in B.pre_crit_type.value_counts().items()}, post={k: int(v) for k, v in B.post_crit_type.value_counts().items()}),
         by_source={s: dict(n=int(len(g)), d_bottleneck_median=float(g.d_bottleneck.median()), fate={k: int(v) for k, v in g.fate.value_counts().items()},
                            bridge_share=float(g.bridge_on_post_path.astype(bool).mean())) for s, g in B.groupby("source")},
         qc=dict(settings=qc.settings(), env=ENV, seeds=SEEDS, tmin=TMIN, inputs={p: hashlib.sha256(open(os.path.join(EX, p), "rb").read()).hexdigest() for p in ["out/windows/pairs.csv"] + [f"out/scen_gk9_v29_link/v16u8/seg_{sd}.npz" for sd in SEEDS]}))
json.dump(S, open(F_S, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: v for k, v in S.items() if k != "qc"}, indent=1, default=float))
