"""PERC3/PERC4 on the 9 field-like networks (perc34_fl_prereg.md; 25 Dec 2026). Per network: for each state and injection interval,
T*_rad(R), log G(R), continuum predictors P_H, P_G, P_D within R, invasion-percolation T*_IP(R), binding constriction (r_b, segment).
Functions widest/radial_G (perc3_radial) and invasion_from (perc4_radial_theory) imported unchanged.
usage (from dfnhm/examples/field_analysis/windows): python3 perc34_fl_v1.py --seeds 27,59 [--np 2] -> out/perc34_fl_v1/r<seed>.json"""
import os, sys, json, argparse, numpy as np
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTD = os.path.join(EX, "out", "perc34_fl_v1")
STATES = ["pre", "G", "K9o", "GK9o"]; RAD = [5, 10, 15, 20, 25]; r0 = 0.5
def job(seed):
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, seed); net = M.fw.m.net; m = M.fw.m
    os.chdir(EX); sys.path.insert(0, EX); import perc3_radial as P3, perc4_radial_theory as P4
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{seed}.npz")); assert np.array_equal(net.seg_i, z["seg_i"])
    X = np.asarray(net.nodes); si, sj, ln, n = np.asarray(net.seg_i), np.asarray(net.seg_j), np.asarray(net.seg_len, float), len(net.nodes)
    lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
    W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
    src = {k: v for k, v in W0.items() if k.startswith("inj") and lab[v] == main_}
    o = np.argsort(np.r_[si, sj], kind="stable"); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]; a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]
    ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]; mid = 0.5 * (X[si] + X[sj]); res = dict(sources=sorted(src), states={})
    for st in STATES:
        b = z[f"b_{st}"]; Tlog = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); a_w = np.r_[Tlog, Tlog][o]; out = {}
        for k, s in src.items():
            bb = P3.widest(n, ptr, a_to, a_w, s); d = np.hypot(*(X - X[s]).T)
            Ts = [float(bb[d >= r].max()) for r in RAD]; Gs = [P3.radial_G(n, si, sj, ln, 10 ** Tlog, s, d >= r) for r in RAD]
            Tq, rq, sq = P4.invasion_from(n, ptr, a_to, a_w, a_seg, s, d)
            Tip = [float(np.min(Tq[:np.searchsorted(rq, R, side="left") + 1])) if (rq >= R).any() else None for R in RAD]
            k25 = np.searchsorted(rq, 25, side="left") + 1 if (rq >= 25).any() else len(Tq); ib = int(np.argmin(Tq[:k25])); bseg = int(sq[ib])
            rb = float(np.hypot(*(mid[bseg] - X[s])))
            comp = lab[si] == lab[s]; rs = np.hypot(*(mid - X[s]).T); P = []
            for R in RAD:
                mm = comp & (rs <= R); w = ln[mm]; t = 10 ** Tlog[mm]
                P.append(dict(PH=float(np.log10(w.sum() / np.sum(w / t))), PG=float(np.sum(w * Tlog[mm]) / w.sum()),
                              PD=float(np.sum(w / np.maximum(rs[mm], 0.5) ** 2 * Tlog[mm]) / np.sum(w / np.maximum(rs[mm], 0.5) ** 2))))
            out[k] = dict(Tstar=Ts, logG=[float(np.log10(g)) if (g is not None and np.isfinite(g) and g > 0) else None for g in Gs], Tip=Tip, rb=rb, bseg=bseg, logT_b=float(Tq[ib]), P=P)
        res["states"][st] = out
    os.makedirs(OUTD, exist_ok=True); json.dump(res, open(os.path.join(OUTD, f"r{seed}.json"), "x")); print("done", seed, flush=True); return seed
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", required=True); ap.add_argument("--np", type=int, default=2); a = ap.parse_args()
    S = [int(x) for x in a.seeds.split(",")]
    for s in S: assert not os.path.exists(os.path.join(OUTD, f"r{s}.json"))
    with Pool(a.np) as p: p.map(job, S)
