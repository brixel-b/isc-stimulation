"""Local channelling/backbone indicators (localind_prereg.md; 25 Dec 2026, descriptive; Bernard 19:33).
usage (from dfnhm/examples/field_analysis/windows): python3 localind_v1.py --seeds 27,59,... [--np 2] -> out/localind_v1/r<seed>.json"""
import os, sys, json, argparse, numpy as np
from multiprocessing import Pool
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTD = os.path.join(EX, "out", "localind_v1")
STATES = ["pre", "G", "K9o", "GK9o"]; DP = 1e4; RWIN = 25.0
def dq(l, a):
    return float(np.sum(l * a) ** 2 / np.sum(l * a ** 2) / l.sum()) if a.sum() > 0 else np.nan
def l90(l, a):
    w = l * a; o = np.argsort(-w); c = np.cumsum(w[o]) / max(w.sum(), 1e-300); return float(l[o][:np.searchsorted(c, 0.9) + 1].sum() / l.sum())
def job(seed):
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, seed); fw = M.fw; net = fw.m.net; m = fw.m
    from dfnhm.flow import solve, segment_flux
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{seed}.npz")); assert np.array_equal(net.seg_i, z["seg_i"])
    si, sj, ln = net.seg_i, net.seg_j, net.seg_len; n = len(net.nodes); X = np.asarray(net.nodes); bh = z["bh"].astype(bool); W = {k: int(v) for k, v in net.wells.items()}
    edge = np.unique(np.concatenate([np.asarray(v) for v in net.side.values()])); mid = 0.5 * (X[si] + X[sj]); pairs = [(s, o) for s, o in M.pairs]
    res = dict(pairs=[f"{s}>{o}" for s, o in pairs], states={})
    def bott(Tlog, s, o):
        w = np.where(bh, Tlog.max() + 5, Tlog); cost = (w.max() + 1.0) - w   # max spanning tree = min spanning tree of cost
        # keep the best segment per node pair
        key = np.minimum(si, sj).astype(np.int64) * n + np.maximum(si, sj); o_ = np.lexsort((cost, key)); first = np.r_[True, key[o_][1:] != key[o_][:-1]]; sel = o_[first]
        G = coo_matrix((cost[sel], (si[sel], sj[sel])), shape=(n, n)).tocsr(); Tr = minimum_spanning_tree(G); Tr = Tr + Tr.T
        segof = {(min(a, b), max(a, b)): k for k, a, b in zip(sel, si[sel], sj[sel])}
        _, pred = breadth_first_order(Tr, s, directed=False, return_predecessors=True)
        if pred[o] < 0 and o != s: return None, np.nan
        path = []; x = o
        while x != s: y = pred[x]; path.append(segof[(min(x, y), max(x, y))]); x = y
        path = np.array(path); kk = path[np.argmin(w[path])]; return int(kk), float(w[kk])
    pre_b = {}
    for st in STATES:
        b = z[f"b_{st}"]; T = b ** 3 / (12 * m.fluid.mu); Tlog = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu))
        D = {}
        for s, o in pairs:
            p, out = solve(net, T, np.array([W[s], W[o]]), np.array([m.p0 + DP, m.p0])); q = np.abs(segment_flux(net, T, p)); Q = float(abs(out[W[s]]))
            live = ~(np.isnan(p[si]) | np.isnan(p[sj])) & (q > 0)
            kb, tb = bott(Tlog, W[s], W[o])
            if st == "pre": pre_b[(s, o)] = (kb, tb)
            k0 = pre_b[(s, o)][0]
            D[f"{s}>{o}"] = dict(d_Q=dq(ln[live], q[live]) if live.any() else None, L90=l90(ln[live], q[live]) if live.any() else None,
                                 L_flow=float(ln[q >= 0.01 * Q].sum()) if Q > 0 else 0.0, logC=float(np.log10(Q / DP)) if Q > 0 else None,
                                 logT_b=tb, s_b_own=float(q[kb] / Q) if (Q > 0 and kb is not None) else None, s_b_pre=float(q[k0] / Q) if (Q > 0 and k0 is not None) else None)
        R = {}
        for s in sorted({s for s, _ in pairs}):
            p, out = solve(net, T, np.r_[edge, W[s]], np.r_[np.full(len(edge), m.p0), m.p0 + DP]); q = np.abs(segment_flux(net, T, p))
            win = (np.hypot(*(mid - X[W[s]]).T) <= RWIN) & ~(np.isnan(p[si]) | np.isnan(p[sj])) & (q > 0) & ~bh
            R[s] = dict(d_Q25=dq(ln[win], q[win]), L90_25=l90(ln[win], q[win]), L_win=float(ln[win].sum()))
        res["states"][st] = dict(dipole=D, radial25=R)
    os.makedirs(OUTD, exist_ok=True); fn = os.path.join(OUTD, f"r{seed}.json"); json.dump(res, open(fn, "x")); print("done", seed, flush=True); return seed
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", required=True); ap.add_argument("--np", type=int, default=2); a = ap.parse_args()
    S = [int(x) for x in a.seeds.split(",")]
    for s in S: assert not os.path.exists(os.path.join(OUTD, f"r{s}.json"))
    with Pool(a.np) as p: p.map(job, S)
