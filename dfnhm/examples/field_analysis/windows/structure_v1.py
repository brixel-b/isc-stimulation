"""Part B of abl_bb_prereg.md (25 Dec 2026, descriptive; procedure written before running): pre' structure and flow backbone of all 125
passing networks. usage (from dfnhm/examples/field_analysis/windows): python3 structure_v1.py [--np 2] -> out/structure_v1.json"""
import os, sys, json, glob, argparse, numpy as np
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTF = os.path.join(EX, "out", "structure_v1.json")
A_ = argparse.ArgumentParser(); A_.add_argument("--np", type=int, default=2); A_.add_argument("--only", default=""); a = A_.parse_args()
if not a.only: assert not os.path.exists(OUTF)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
S3I, S1I = ["inj1p3", "inj1p4"], ["inj1p1", "inj1p2", "inj1p5", "inj2p1"]
JOBS = []
for ens, d in (("first", os.path.join(EX, "out", "scen_k9_v18", "v16u8")), ("E1", os.path.join(EX, "out", "scen_e1_v24", "v16u8"))):
    for fz in sorted(glob.glob(os.path.join(d, "seg_*.npz"))):
        sd = int(os.path.basename(fz)[4:-4]); r = json.load(open(os.path.join(d, f"r{sd}.json")))
        if r.get("passes", True): JOBS.append((ens, sd, fz))
if a.only: JOBS = [j for j in JOBS if str(j[1]) in a.only.split(",")]
def bottleneck(si, sj, w, n, pairs):
    o = np.argsort(-w, kind="stable"); par = np.arange(n); res = {}; todo = dict(enumerate(pairs))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in o:
        u, v = f(si[e]), f(sj[e])
        if u == v: continue
        par[u] = v
        for i in [i for i, (p, q) in todo.items() if f(p) == f(q)]: res[i] = float(w[e]); del todo[i]
        if not todo: break
    return [res.get(i, np.nan) for i in range(len(pairs))]
def job(arg):
    ens, sd, fz = arg
    import p2n_core as C
    from dfnhm.backbone import analyse
    CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zm = fw.Z; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0)
    edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
    Z = np.load(fz); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"]) and np.array_equal(sj, Z["seg_j"])
    b = Z["b_pre"]; ln = np.asarray(net.seg_len); bh = np.asarray(fw.S["bh"], bool); fid = np.asarray(net.seg_fid)
    zone = np.asarray(net.fr.zone)[fid]; isf = np.asarray(net.fr.is_fault, bool)[fid]; seal = np.asarray(net.fr.sealed, bool)[fid]; FN = list(Zm.FNAMES)
    zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone]); out = dict(ens=ens, seed=sd)
    for src in ("inj1p1", "inj1p4"):
        A = analyse(fw.m, b, mode="radial", well=src); q = np.abs(A["field"]["q"]) / abs(A["Q"]); live = A["field"]["live"]; q[~live] = 0
        bb = (q >= 1e-3) & ~bh; w = ln * q; oo = np.argsort(-w[live]); cum = np.cumsum(w[live][oo]) / w[live].sum()
        Lbb = float(ln[bb].sum()); out[src] = dict(L_bb=Lbb, dQ=float(A["d_Q"]), L90=float(ln[live][oo][:np.searchsorted(cum, 0.9) + 1].sum() / ln[live].sum()),
                                                  share_S1=float(ln[bb & (zs == "S1")].sum() / Lbb) if Lbb else None, share_S3=float(ln[bb & (zs == "S3")].sum() / Lbb) if Lbb else None,
                                                  share_bg=float(ln[bb & (zs == "bg")].sum() / Lbb) if Lbb else None)
    lt = np.where(bh, np.inf, np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))); n = len(X)
    P = [(int(net.wells[u]), int(net.wells[v])) for u in S3I for v in S1I]; tb = np.array(bottleneck(si, sj, lt, n, P), float); tb[~np.isfinite(tb)] = np.nan
    out["T_S3S1_median"] = float(np.nanmedian(tb)) if np.isfinite(tb).any() else None; out["T_S3S1_min"] = float(np.nanmin(tb)) if np.isfinite(tb).any() else None
    mid = 0.5 * (X[si] + X[sj]); near = np.zeros(len(si), bool)
    for h in ("HS2", "HS4", "HS5", "HS3", "HS8", "HS1"): near |= np.linalg.norm(mid - np.asarray(Zm.XY[Zm.INJ[h]])[:2], axis=1) <= 10.0
    out["sealed_len_10m"] = float(ln[near & seal & ~bh].sum()); out["dz_len_10m"] = float(ln[near & (zs != "bg") & ~isf & ~bh].sum())
    out["dz_len_10m_S1"] = float(ln[near & (zs == "S1") & ~isf & ~bh].sum()); out["dz_len_10m_S3"] = float(ln[near & (zs == "S3") & ~isf & ~bh].sum())
    print(ens, sd, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items() if not isinstance(v, dict)}), flush=True)
    return out
if __name__ == "__main__":
    with Pool(a.np) as pool: R = pool.map(job, JOBS, chunksize=1)
    if not a.only: json.dump(R, open(OUTF, "x"), indent=1)
    else: print(json.dumps(R[0])[:600])
