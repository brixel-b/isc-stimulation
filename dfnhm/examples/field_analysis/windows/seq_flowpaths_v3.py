"""seq_flowpaths_v3 (30 Dec 2026, DESCRIPTIVE) = seq_flowpaths_v2 with steady_refined_v2 (Jacobi scaling; gate 1e-8). v2 docstring: seq_flowpaths_v1 with the steady solve of steady_refined_v2 (relative pressure,
iterative refinement) and the amended steady gate (Bernard 15:50, logged before use); v1 stopped at the 1e-8 gate before writing.
v1 docstring: Bernard 15:20 "yes" to a step-by-step kinematic figure per best network.
For each best network (27, 218, 199) of the v16u9 reference and each stimulation in field order (HS2, HS4, HS5, HS3, HS8, HS1), on the
step states of out/scen_gk9_v29_seq (state before the step = state after the previous one, pre' for the first):
 - radial steady flow share |q|/Q per segment from the stimulated interval (dfnhm.backbone.analyse, as xh_flowpaths_v2 A), before and
   after the step; steady QC (dfnhm.qc.steady_qc) on each solve, gated;
 - widest paths from the stimulated interval to every packed interval (tie-robust maximum spanning tree, as xh_flowpaths_v2 C),
   bottleneck log T and segment per interval, before and after the step;
 - model cross-hole pressure responses of the field pairs (out/onset/pairs.csv with finite dlog_ton) after the step, from the step
   records (resp, ton_on): log10(t_on pre / t_on step), onsets floored at 20 s as seis_seq_v16u9_v1.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B seq_flowpaths_v3.py -> out/seq_flowpaths_v3/s<seed>.npz/.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "seq_flowpaths_v3"); os.makedirs(OUT, exist_ok=True)
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
import steady_refined_v2 as SR
from dfnhm import qc as QC
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SEEDS = [int(v) for v in os.environ.get("SEQ_SEEDS", "27,218,199").split(",")]; SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8")
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv"), encoding="utf-8"); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
FIELD = {f"{a}>{b}": float(d) for a, b, d in zip(O.source, O.obs, O.dlog_ton)}
def onset_gain(pre, st, p):
    a_, b_ = pre.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
    if a_ and b_ and np.isfinite(a_) and np.isfinite(b_) and a_ > 0 and b_ > 0 and not (a_ <= 20 and b_ <= 20): return float(np.log10(max(a_, 20) / max(b_, 20)))
    return None
for sd in SEEDS:
    FN = os.path.join(OUT, f"s{sd}"); assert not os.path.exists(FN + ".json")
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); R = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8"))
    bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu; WELLS = [w for w in net.wells if w.startswith(("inj", "prp"))]
    def widest(w):
        o = np.lexsort((np.arange(len(w)), -np.round(w, 9))); par = np.arange(n); adj = [[] for _ in range(n)]
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for e in o:
            u, v = f(si[e]), f(sj[e])
            if u == v: continue
            par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
        return adj
    def path(adj, w, a, b):
        prev = {a: (-1, -1)}; st = [a]
        while st:
            x = st.pop()
            for y, e in adj[x]:
                if y not in prev: prev[y] = (x, e); st.append(y)
        if b not in prev: return [], np.nan, -1
        es = []; x = b
        while x != a: x, e = prev[x]; es.append(e)
        es2 = [e for e in es if not bh[e]]
        if not es2: return es, np.inf, -1
        k = min(es2, key=lambda e: (round(w[e], 9), e)); return es, float(w[k]), int(k)
    order = R["seq"]["order"]; prevname = "pre"; res = dict(seed=sd, order=order, steps={}, field=FIELD); arr = {}; qcs = []
    for k, h in enumerate(order):
        nm = f"after_{h}"; src = fw.Z.INJ[h]; s0 = int(net.wells[src]); rec = dict(hs=h, source=src)
        for tag, key in (("before", f"b_{prevname}"), ("after", f"b_{nm}")):
            b = Zs[key]; T = b ** 3 / (12 * mu)
            p_, q_, Q_, live_, c_ = SR.radial(net, T, s0, edge); qcs.append(dict(step=nm, state=tag, **c_))
            q = np.abs(q_) / abs(Q_) if Q_ != 0 else np.zeros(len(si)); q[~live_] = 0; q[bh] = 0; arr[f"a_{h}_{tag}"] = q
            lT = np.log10(fw.m.fluid.rho_g * T); lTc = np.where(bh, lT.max() + 5, lT); adj = widest(lTc); used = np.zeros(len(si), bool); bn = {}
            for o in WELLS:
                if o == src: continue
                es, bt, be = path(adj, lTc, s0, int(net.wells[o])); used[es] = True; bn[o] = dict(bottleneck_logT=bt, seg=be)
            arr[f"wp_{h}_{tag}"] = used & ~bh; rec[tag] = dict(Q=float(Q_), bottlenecks=bn)
        st = R["states"][nm]; pre = R["states"]["pre"]
        rec["responses"] = {p: dict(resp=bool(st.get(p, {}).get("resp")), gain=onset_gain(pre, st, p)) for p in FO}
        g = [v["gain"] for v in rec["responses"].values() if v["gain"] is not None]; rec["onset_gain_median"] = float(np.median(g)) if g else None
        rec["n_resp"] = int(sum(v["resp"] for v in rec["responses"].values())); res["steps"][nm] = rec; prevname = nm
        print(sd, h, src, "Q", round(rec["before"]["Q"], 9), "->", round(rec["after"]["Q"], 9), "n_resp", rec["n_resp"], "gain", rec["onset_gain_median"], flush=True)
    res["qc"] = dict(settings=QC.settings(), env={k: os.environ.get(k) for k in ("P2N_BC", "IV_T0", "OVR_SITESEC", "LINK_FILE")}, steady=QC.gate(*qcs))
    np.savez(FN + ".npz", well_names=np.array(WELLS), well_nodes=np.array([int(net.wells[w]) for w in WELLS]), **arr)
    json.dump(res, open(FN + ".json", "x", encoding="utf-8"), indent=1, default=float)
    print(sd, "done; max steady rel residual", max(c["rel_residual"] for c in qcs), "max imbalance/Q", max(c["max_imbalance_over_Q"] for c in qcs), flush=True)
