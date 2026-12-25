"""Connectivity indicators of the 9 field-like networks, pre' and post (indicators_fl_prereg.md; 25 Dec 2026, descriptive; Bernard 19:12).
Uses p2m_metrics.state_metrics unchanged, with the 160 m box edge as the steady-flow sink (patched outer_nodes, in this process only), plus
linear-flow channelling (dfnhm.backbone.analyse, mode linear).
usage (from dfnhm/examples/field_analysis/windows): python3 indicators_fl_v1.py [--np 2] -> out/indicators_fl_v1.json"""
import os, sys, json, argparse, numpy as np
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTF = os.path.join(EX, "out", "indicators_fl_v1.json")
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; STATES = ["pre", "G", "K9o", "GK9o"]
def job(seed):
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, seed); fw = M.fw; net = fw.m.net
    OUT_ = np.unique(np.concatenate([np.asarray(v) for v in net.side.values()])); type(net).outer_nodes = property(lambda self: OUT_); fw.pairs = M.pairs
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{seed}.npz")); assert np.array_equal(net.seg_i, z["seg_i"]) and np.array_equal(np.asarray(fw.S["bh"], bool), z["bh"])
    os.chdir(EX); sys.path.insert(0, EX); import p2m_metrics as PM
    from dfnhm.backbone import analyse
    res = dict(n_edge_nodes=int(len(OUT_)))
    for st in STATES:
        b = z[f"b_{st}"]; out = PM.state_metrics(fw, b)
        out["M2_extra"] = {}
        for s in out["M2"]:
            A = analyse(fw.m, b, mode="radial", well=s); out["M2_extra"][s] = dict(L_topo=float(A["L_topo"]), L_live=float(A["L_live"]), n_frac_flow=int(A["n_frac_flow"]))
        A = analyse(fw.m, b, mode="linear", well="inj1p1"); out["linear"] = dict(d_Q=float(A["d_Q"]), L_flow=float(A["L_flow"]), L_topo=float(A["L_topo"]), n_frac_flow=int(A["n_frac_flow"]), Q=float(A["Q"]))
        res[st] = out
    print("done", seed, flush=True); return seed, res
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--np", type=int, default=2); a = ap.parse_args(); assert not os.path.exists(OUTF)
    with Pool(a.np) as p: R = dict(p.map(job, SEEDS))
    json.dump({str(k): v for k, v in R.items()}, open(OUTF, "x"), default=float); print("written", OUTF)
