"""PERC8 on the 9 field-like networks (perc8_2b_fl_prereg.md). usage: python3 perc8_fl_v1.py --seeds 27,59 [--np 2] -> out/perc8_fl_v1/r<seed>.json"""
import os, sys, json, argparse, numpy as np
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTD = os.path.join(EX, "out", "perc8_fl_v1"); NR = 30
def job(seed):
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, seed); fw = M.fw; net = fw.m.net; m = fw.m
    os.chdir(EX); sys.path.insert(0, EX)
    from perc4_radial_theory import invasion_from
    from perc7_signature import tsep
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components, dijkstra
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{seed}.npz")); bh = z["bh"].astype(bool); assert np.array_equal(net.seg_i, z["seg_i"])
    b0, s0 = fw.properties(np.zeros(9), np.zeros(9), 0.0); chk = float(np.max(np.abs(np.log10(b0) - np.log10(z["b_pre"]))))
    si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); X = np.asarray(net.nodes); L = np.maximum(np.asarray(net.seg_len), 1e-6)
    mid = 0.5 * (X[si] + X[sj]); fid = np.asarray(net.seg_fid); core = np.asarray(net.fr.is_fault)[fid] & ~bh
    lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
    W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
    src = [(k, "INJ" if k.startswith("inj") else "OBS", v) for k, v in W0.items() if lab[v] == main_ and (k.startswith("inj") or k.startswith("prp"))]
    XW = X[list(W0.values())]; lo, hi = XW.min(0) - 5, XW.max(0) + 5
    rng = np.random.default_rng(8000 + seed); idx = np.flatnonzero(((mid >= lo) & (mid <= hi)).all(1) & (lab[si] == main_) & core)
    src += [(f"RND-core-{i}", "RND-core", int(si[p])) for i, p in enumerate(rng.choice(idx, NR, replace=True, p=L[idx] / L[idx].sum()))]
    ST = {}
    for st in ("pre", "GK9o"):
        b = z[f"b_{st}"]; lT = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); ST[st] = dict(b=b, s=s0, lT=np.where(bh, lT.max() + 5, lT))
    o = np.argsort(np.r_[si, sj], kind="stable"); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
    a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
    Dseg = 10 ** ST["pre"]["lT"] / np.maximum(s0 * m.fluid.rho_g, 1e-300)   # hydraulic diffusivity T/S with S = rho g s (s per unit head is s0 * rho g)
    Wt = coo_matrix((L / np.sqrt(Dseg), (si, sj)), shape=(n, n)).tocsr(); rows = []
    for k, cls, s_ in src:
        d = np.hypot(*(X - X[s_]).T); r = dict(seed=seed, k=k, cls=cls)
        for st in ("pre", "GK9o"):
            Tq, rq, sq = invasion_from(n, ptr, a_to, ST[st]["lT"][a_seg], a_seg, s_, d); j = np.flatnonzero(rq >= 25)
            if not j.size: r[f"bseg_{st}"] = -1; r[f"rb_{st}"] = None; r[f"T_{st}"] = None; continue
            jb = int(np.argmin(Tq[:j[0] + 1])); r[f"bseg_{st}"] = int(sq[jb]); r[f"rb_{st}"] = float(np.hypot(*(mid[sq[jb]] - X[s_]))); r[f"T_{st}"] = float(Tq[jb])
        if cls == "INJ" and r["bseg_pre"] >= 0 and r["bseg_GK9o"] >= 0:
            tof = dijkstra(Wt, directed=False, indices=s_); r["tau_c"] = float(min(min(tof[si[r[f"bseg_{q}"]]], tof[sj[r[f"bseg_{q}"]]]) for q in ("pre", "GK9o")))
        rows.append(r)
    wells = [k for k, v in W0.items() if lab[v] == main_]; tt = np.asarray(fw.grid(1.0, 1.0e4, 12)); Q = 1e-6; sim = {}
    for st in ("pre", "GK9o"):
        sol = fw.LT(m, b=ST[st]["b"], s=ST[st]["s"])
        for k in [w for w in wells if w.startswith("inj")]:
            out = fw.fxh(m, k, [x for x in wells if x != k], Q, tt, sol); t_ = np.asarray(out["t"]); mk = t_ > 0
            sim[(k, st)] = (t_[mk], np.asarray(out["dp_well"])[mk] / Q, {x: np.asarray(v)[mk] / Q for x, v in out["dp_obs"].items()})
    orows = []
    for r in rows:
        if r["cls"] != "INJ" or (r["k"], "pre") not in sim or r["bseg_pre"] < 0 or r["bseg_GK9o"] < 0: continue
        same = r["bseg_pre"] == r["bseg_GK9o"]; r["rb_star"] = max(r["rb_pre"] if same else min(r["rb_pre"], r["rb_GK9o"]), 0.5)
        t_, p0, o0 = sim[(r["k"], "pre")]; _, p1, o1 = sim[(r["k"], "GK9o")]; r["tsep_src"] = tsep(t_, p0, p1)
        for ob in o0:
            if o0[ob][-1] <= 1e-12 or o1[ob][-1] <= 1e-12: continue
            orows.append(dict(seed=seed, k=r["k"], obs=ob, dist=float(np.hypot(*(X[W0[ob]] - X[W0[r["k"]]]))), rb_star=r["rb_star"], tau_c=r.get("tau_c"), tsep_obs=tsep(t_, o0[ob], o1[ob])))
    os.makedirs(OUTD, exist_ok=True); json.dump(dict(rows=rows, orows=orows, check_pre_b=chk, n_rnd_candidates=int(len(idx))), open(os.path.join(OUTD, f"r{seed}.json"), "x")); print("done", seed, flush=True); return seed
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", required=True); ap.add_argument("--np", type=int, default=2); a = ap.parse_args()
    S = [int(x) for x in a.seeds.split(",")]
    for s in S: assert not os.path.exists(os.path.join(OUTD, f"r{s}.json"))
    with Pool(a.np) as p: p.map(job, S)
