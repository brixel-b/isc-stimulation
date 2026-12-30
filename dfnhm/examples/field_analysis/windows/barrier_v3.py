"""barrier_v3 (31 Dec 2026; rules barrier_prereg.md + barrier_amend1.md + barrier_amend2.md, committed before running) = v2 with every source
that has a kept pair re-checked after each trial seal.
v2: barrier_v2 (amendment 1, candidate loop with protection by response)
v1: barrier_v1 (rules barrier_prereg.md stage 1): a local barrier on the INJ1-1 -> PRP3-1 route in
the v16u9 pre' state of the 4 field-like networks, built greedily on the widest path, checked with the January INJ1-1 transient;
then the January check of all sources in pre' vs pre''. usage: python3 -I -B barrier_v1.py [seeds] -> out/barrier_v1/"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "barrier_v3"); os.makedirs(OUT, exist_ok=True)
SEEDS = [int(s) for s in (sys.argv[1] if len(sys.argv) > 1 else "27,199,218,247").split(",")]
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.qc import transient_qc, settings, gate
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); WP = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8")
CLS = {(r.source, r.obs): r.pre_class for r in WP.itertuples()}; STEPS = ["after_HS2", "after_HS4", "after_HS5", "after_HS3", "after_HS8", "after_HS1"]
for sd in SEEDS:
    FN = os.path.join(OUT, f"barrier_{sd}.json"); assert not os.path.exists(FN)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu; rg = fw.m.fluid.rho_g
    b_pre, s_pre = Zs["b_pre"].copy(), Zs["s_pre"]; changed = np.zeros(len(si), bool)
    for k in STEPS: changed |= ~np.isclose(Zs[f"b_{k}"], b_pre, rtol=0, atol=0)
    for h in ("HS2", "HS4", "HS5", "HS3", "HS8", "HS1"): changed |= np.asarray(Zs[f"newbr_{h}"], bool)
    L = np.linalg.norm(X[si] - X[sj], axis=1); lT = lambda b: np.log10(rg * b ** 3 / (12 * mu)); b_seal = (12 * mu * 1e-15 / rg) ** (1 / 3)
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
    def path(adj, a, b):
        prev = {a: (-1, -1)}; st = [a]
        while st:
            x = st.pop()
            for y, e in adj[x]:
                if y not in prev: prev[y] = (x, e); st.append(y)
        if b not in prev: return []
        es = []; x = b
        while x != a: x, e = prev[x]; es.append(e)
        return es
    w0 = np.where(bh, lT(b_pre).max() + 5, lT(b_pre)); adj0 = widest(w0); Rj = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8"))["states"]["pre"]
    KEEP = [(s_, o) for (s_, o) in M.pairs if CLS.get((s_, o)) == "RESPONDS" and Rj.get(f"{s_}>{o}", {}).get("resp")]
    route = {p: set(path(adj0, int(net.wells[p[0]]), int(net.wells[p[1]]))) for p in KEEP}; nprot = len(KEEP); prot = np.zeros(len(si), bool)
    for p in KEEP: prot[list(route[p])] = True
    excl = bh | changed
    def jan(src, b, obs=None):
        sol = fw.LT(fw.m, b=b, s=s_pre); q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H
        obs = obs or [o for (s_, o) in M.pairs if s_ == src]; tt = np.asarray(fw.grid(1.0, dur, 12)); xh = fw.fxh(fw.m, src, obs, Q, tt, sol)
        qc = transient_qc(sol, tt, {int(net.wells[src]): Q}); qc.update(seed=sd, src=src); t1 = np.arange(0.0, np.floor(dur) + 1.0); out = {}
        for o in obs:
            dp = np.asarray(xh["dp_obs"][o]) / 1e3; x1 = np.interp(t1, np.r_[0.0, tt[tt > 0]], np.r_[0.0, dp[tt > 0]]); R = M.WL.process(t1, x1, M.q[src], M.sig[(src, o)], dur)
            out[o] = dict(resp=bool(np.isfinite(R["ton"])), dp_end=float(x1[-1]))
        return out, qc
    b = b_pre.copy(); sealed = []; rejected = set(); qcs = []; status = None; trials = 0
    r0, q = jan("inj1p1", b); qcs.append(q); hist = [dict(n_sealed=0, length=0.0, dp_end=r0["prp3p1"]["dp_end"], resp=r0["prp3p1"]["resp"])]
    a_, b_ = int(net.wells["inj1p1"]), int(net.wells["prp3p1"])
    while True:
        w = np.where(bh, lT(b_pre).max() + 5, lT(b)); es = sorted([e for e in path(widest(w), a_, b_) if not excl[e] and e not in rejected], key=lambda e: (round(float(w[e]), 9), e))
        if not es: status = "FAIL (all candidates on the widest path rejected)"; break
        e = es[0]
        if sum(L[s] for s in sealed) + L[e] > 5.0: status = "FAIL (budget)"; break
        if trials >= 300: status = "FAIL (300 trials)"; break
        trials += 1; b[e] = b_seal; lost = []
        srcs = ["inj1p1"] + sorted({p[0] for p in KEEP if p[0] != "inj1p1"}); res_ = {}
        for src in srcs:
            r, q = jan(src, b); qcs.append(q); res_[src] = r
            lost += [f"{src}>{o}" for o in r if (src, o) in KEEP and not r[o]["resp"]]
            if lost: break
        if lost:
            b[e] = b_pre[e]; rejected.add(int(e)); print(sd, "reject", int(e), round(float(lT(b_pre)[e]), 2), "lost", lost[:4], flush=True); continue
        sealed.append(int(e)); rp = res_["inj1p1"]["prp3p1"]
        hist.append(dict(n_sealed=len(sealed), length=float(sum(L[s] for s in sealed)), seg=int(e), logT_before=float(lT(b_pre)[e]), protected_by_route=bool(prot[e]), sources_checked=srcs, dp_end=rp["dp_end"], resp=rp["resp"]))
        print(sd, hist[-1], flush=True)
        if not rp["resp"]: status = "OK"; break
    g = gate(*qcs); jc = []
    if status == "OK":
        for src in sorted({s_ for s_, _ in M.pairs}):
            r1, q1_ = jan(src, b_pre); r2, q2_ = jan(src, b); qcs += [q1_, q2_]
            for o in r1: jc.append(dict(seed=sd, source=src, obs=o, field=CLS.get((src, o), "not tested"), resp_pre=r1[o]["resp"], resp_prebar=r2[o]["resp"], dp_end_pre=r1[o]["dp_end"], dp_end_prebar=r2[o]["dp_end"]))
        g = gate(*qcs)
    fid = np.asarray(net.seg_fid)
    rec = dict(seed=sd, status=status, trials=trials, rejected=sorted(rejected), n_kept_pairs=len(KEEP), sealed=sealed, sealed_fid=[int(fid[e]) for e in sealed], sealed_length_m=float(sum(L[s] for s in sealed)), n_protected_pairs=nprot, n_protected_segments=int(prot.sum()), history=hist, b_seal=float(b_seal), qc=dict(settings=settings(), transient=g))
    json.dump(rec, open(FN, "x", encoding="utf-8"), indent=1, default=float)
    if jc: pd.DataFrame(jc).to_csv(os.path.join(OUT, f"jan_check_{sd}.csv"), index=False, encoding="utf-8")
    print(sd, status, "sealed", len(sealed), "length", round(rec["sealed_length_m"], 2), flush=True)
    if jc:
        J = pd.DataFrame(jc); J["change"] = np.where(J.resp_pre == J.resp_prebar, "same", np.where(J.resp_pre, "lost", "gained"))
        print(J.groupby(["field", "change"]).size().to_string(), flush=True)
