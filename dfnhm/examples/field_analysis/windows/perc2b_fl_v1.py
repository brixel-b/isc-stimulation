"""PERC2b on the 9 field-like networks (perc8_2b_fl_prereg.md). usage: python3 perc2b_fl_v1.py --seeds 27,59 [--np 2] -> out/perc2b_fl_v1/r<seed>.json"""
import os, sys, json, argparse, numpy as np
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTD = os.path.join(EX, "out", "perc2b_fl_v1")
FGRID = np.round(np.arange(0.20, 1.0001, 0.05), 2); NDRAW = 40; L0 = 160.0
WIN = {40: [(40, 40), (80, 40), (40, 80), (80, 80)], 80: [(20, 20), (60, 20), (20, 60), (60, 60)], 160: [(0, 0)]}
def job(seed):
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, seed); net = M.fw.m.net; m = M.fw.m
    os.chdir(EX); sys.path.insert(0, EX)
    from perc2_intrinsic import comps, invasion
    from perc2b_intrinsic import dQ
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{seed}.npz")); bh = z["bh"].astype(bool); assert np.array_equal(net.seg_i, z["seg_i"])
    si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); X = np.asarray(net.nodes); ln = np.asarray(net.seg_len, float); fid = np.asarray(net.seg_fid)
    core = np.asarray(net.fr.is_fault)[fid] & ~bh; stoch = ~core & ~bh; nf = int(fid.max()) + 1; rng = np.random.default_rng(2000 + seed); res = dict(dil={}, n_core_seg=int(core.sum()), n_stoch_seg=int(stoch.sum()))
    for W, origins in WIN.items():
        res["dil"][str(W)] = []
        for (ox, oy) in origins:
            if W == L0: inside = np.ones(len(si), bool); side = {k: np.asarray(v) for k, v in net.side.items()}
            else:
                lo = np.array([ox, oy]); hi = lo + W; ins = ((X >= lo) & (X <= hi)).all(1); inside = ins[si] & ins[sj]; cross = ins[si] ^ ins[sj]
                a_in = np.where(ins[si], si, sj)[cross]; a_out = np.where(ins[si], sj, si)[cross]; Xo = X[a_out]
                side = dict(left=a_in[Xo[:, 0] < lo[0]], right=a_in[Xo[:, 0] > hi[0]], bottom=a_in[Xo[:, 1] < lo[1]], top=a_in[Xo[:, 1] > hi[1]])
            base = stoch & inside; S = np.zeros((len(FGRID), 4))
            for i, f in enumerate(FGRID):
                acc = np.zeros(4)
                for _ in range(NDRAW):
                    kf = rng.uniform(size=nf) < f; lab = comps(n, si, sj, base & kf[fid])
                    sp = lambda a, b: np.intersect1d(lab[side[a]], lab[side[b]]).size > 0 if (len(side[a]) and len(side[b])) else False
                    lr, tb = sp("left", "right"), sp("bottom", "top"); acc += [lr, tb, lr or tb, lr and tb]
                S[i] = acc / NDRAW
            res["dil"][str(W)].append(S.tolist())
    mm = ~bh; msi, msj, mln, mfid = si, sj, ln, fid
    for st in ("pre", "G", "K9o", "GK9o"):
        b = z[f"b_{st}"]; Tlog = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); Tl = np.where(mm, Tlog, -99.0); T = np.where(mm, 10 ** Tlog, 0.0); r = {}
        for d, (A, B) in (("LR", ("left", "right")), ("TB", ("bottom", "top"))):
            r[f"Tstar_{d}"] = float(invasion(Tl, msi, msj, n, np.asarray(net.side[A]), np.asarray(net.side[B])))
            try: q = dQ(n, msi, msj, mln, mfid, T, np.asarray(net.side[A]), np.asarray(net.side[B]), mm, L0); r[f"dQ_{d}"], r[f"dQP21_{d}"] = q
            except Exception as e: r[f"dQ_{d}"], r[f"dQP21_{d}"] = None, None; r[f"err_{d}"] = str(e)[:200]
        res[st] = r
    os.makedirs(OUTD, exist_ok=True); json.dump(res, open(os.path.join(OUTD, f"r{seed}.json"), "x")); print("done", seed, {k: res[k] for k in ("pre", "GK9o")}, flush=True); return seed
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", required=True); ap.add_argument("--np", type=int, default=2); a = ap.parse_args()
    S = [int(x) for x in a.seeds.split(",")]
    for s in S: assert not os.path.exists(os.path.join(OUTD, f"r{s}.json"))
    with Pool(a.np) as p: p.map(job, S)
