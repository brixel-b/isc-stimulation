"""seiscon_v4 = seiscon_v3, ALLEV rerun (29 Dec 2026, DESCRIPTIVE): identical to its parent except that the events are ALL catalogue events projected into the model plane (allev.all_events) instead of the near-section subset Z.EV, and the output folder is out/seis3_allev. seiscon_v3 (29 Dec 2026, seis3_prereg.md part 1b): seiscon_v2 on scen_gk9_v28, after-state GK9o2m; only state folder/names, set-up env and output folder changed.
v2 (26 Dec): amendment logged before use - events taken from the model-domain site module (M.fw.Z.EV, as scen_v25 K2); v1 used the
site-coordinate sitesec.EV, about 40 m off the 160 m model domain, so v1 Q2/Q3 distances are invalid (Q1 does not use them). No other change.
Seismicity vs model bottlenecks (seiscon_prereg.md; 26 Dec 2026). usage (from dfnhm/examples/field_analysis/windows):
python3 seiscon_v1.py run --seeds 27,59 [--np 2]; python3 seiscon_v1.py summary -> out/seiscon_v1/summary.json"""
import os, sys, json, argparse, numpy as np, pandas as pd
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTD = os.path.join(EX, "out", "seis3_allev", "part1_seiscon"); XS = [1, 2, 3, 5]; SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
def field_counts():
    D = os.path.join(ROOT, "isc_in", "src", "data"); M = pd.read_csv(os.path.join(D, "interval_midpoints.csv"), index_col=0)
    cat = pd.read_csv(os.path.join(D, "seismic_catalogue_viewer.csv")).dropna(subset=["MA"]); X = cat[["x", "y", "z"]].values.astype(float)
    Q = pd.read_csv(os.path.join(ROOT, "audit", "inputs_amend1", "cs_a1_quick.csv")); Q = Q[Q["shape"].isin(["SAME", "SIMILAR"])].copy()
    for x in XS:
        n = []
        for a, b in zip(Q.source, Q.obs):
            A, B = M.loc[a, ["x", "y", "z"]].values.astype(float), M.loc[b, ["x", "y", "z"]].values.astype(float); v = B - A
            s = np.clip((X - A) @ v / (v @ v), 0, 1); n.append(int((np.linalg.norm(X - (A + s[:, None] * v), axis=1) < x).sum()))
        Q[f"N{x}"] = n
    Q["key"] = Q.source + ">" + Q.obs; return Q
def job(seed):
    os.environ["P2N_BC"] = "noflow"; os.environ["OVR_SITESEC"] = "sitesec_v16"; os.environ["IV_T0"] = "refit_v2"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C, sitesec as SS
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, seed); net = M.fw.m.net; m = M.fw.m
    z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{seed}.npz")); assert np.array_equal(net.seg_i, z["seg_i"]); bh = z["bh"].astype(bool)
    si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(net.nodes); X = np.asarray(net.nodes); mid = 0.5 * (X[si] + X[sj]); W = {k: int(v) for k, v in net.wells.items()}
    EV = __import__("allev").all_events(M.fw.Z); from scipy.spatial import cKDTree; dev = cKDTree(EV).query(mid)[0]   # v2: events in MODEL coordinates (fw.Z, as scen_v25)
    key = np.minimum(si, sj).astype(np.int64) * n + np.maximum(si, sj); TL = {}; TREES = {}
    for st in ("pre", "GK9o2m"):
        tl = np.log10(m.fluid.rho_g * z[f"b_{st}"] ** 3 / (12 * m.fluid.mu)); TL[st] = tl; w = np.where(bh, tl.max() + 5, tl); cost = (w.max() + 1) - w
        o = np.lexsort((cost, key)); sel = o[np.r_[True, key[o][1:] != key[o][:-1]]]
        Tr = minimum_spanning_tree(coo_matrix((cost[sel], (si[sel], sj[sel])), shape=(n, n)).tocsr()); Tr = Tr + Tr.T
        TREES[st] = (Tr, {(min(a, b), max(a, b)): k for k, a, b in zip(sel, si[sel], sj[sel])}, w)
    pred = {}
    def path(st, s, o):
        if (st, s) not in pred: pred[(st, s)] = breadth_first_order(TREES[st][0], s, directed=False, return_predecessors=True)[1]
        P = pred[(st, s)]; segof = TREES[st][1]; out = []; x = o
        if P[o] < 0: return None
        while x != s: y = P[x]; out.append(segof[(min(x, y), max(x, y))]); x = y
        return np.array(out)
    rows = []
    for s_, o_ in M.pairs:
        s, o = W[s_], W[o_]; p0 = path("pre", s, o); p1 = path("GK9o2m", s, o)
        if p0 is None or p1 is None: continue
        w0, w1 = TREES["pre"][2], TREES["GK9o2m"][2]; kb0 = int(p0[np.argmin(w0[p0])]); kb1 = int(p1[np.argmin(w1[p1])])
        ds = np.hypot(*(mid - X[s]).T); nb = p0[~bh[p0]]; nb = nb[(np.abs(ds[nb] - ds[kb0]) <= 2.0) & (nb != kb0)]
        rows.append(dict(key=f"{s_}>{o_}", Tb0=float(w0[kb0]), Tb1=float(w1[kb1]), dT_b=float(w1[kb1] - w0[kb0]), kb0=kb0, kb1=kb1,
                         seg0_dT=float(TL["GK9o2m"][kb0] - TL["pre"][kb0]), pre_on_post=bool(kb0 in set(p1.tolist())), d_b=float(dev[kb0]),
                         d_null_med=float(np.median(dev[nb])) if len(nb) >= 3 else None, n_null=int(len(nb)), r_b=float(ds[kb0])))
    os.makedirs(OUTD, exist_ok=True); json.dump(dict(seed=seed, rows=rows, n_events=int(len(EV))), open(os.path.join(OUTD, f"r{seed}.json"), "x")); print("done", seed, len(rows), flush=True); return seed
def summary():
    from scipy.stats import spearmanr, binomtest
    OUTF = os.path.join(OUTD, "summary.json"); assert not os.path.exists(OUTF); Q = field_counts(); out = dict(Q1={}, Q2={}, Q3={})
    R = {sd: pd.DataFrame(json.load(open(os.path.join(OUTD, f"r{sd}.json")))["rows"]) for sd in SEEDS}
    for x in XS:
        rh = []
        for sd in SEEDS:
            d = Q.merge(R[sd][["key", "dT_b"]], on="key", how="left"); ok = d.dT_b.notna(); rh.append(spearmanr(d.loc[ok, f"N{x}"], d.loc[ok, "dT_b"])[0] if ok.sum() > 4 else np.nan)
        rh = np.array(rh); med = float(np.nanmedian(rh)); npos = int((rh > 0).sum()); nneg = int((rh < 0).sum())
        out["Q1"][str(x)] = dict(rho=rh.tolist(), median=med, n_pos=npos, n_neg=nneg, n_pairs_used=[int(Q.merge(R[sd][["key", "dT_b"]], on="key").dT_b.notna().sum()) for sd in SEEDS],
                                 verdict="ASSOCIATED" if (med >= 0.3 and npos >= 7) else ("INVERSE" if (med <= -0.3 and nneg >= 7) else "NO CLEAR ASSOCIATION"),
                                 field_dlogD_rho=float(spearmanr(Q[f"N{x}"], Q.dlogD)[0]), field_dlogT_rho=float(spearmanr(Q[f"N{x}"], Q.dlogT)[0]))
    fs, ps = [], []
    for sd in SEEDS:
        d = R[sd]; d = d[d.d_null_med.notna()]; zz = np.sign(d.d_null_med - d.d_b); zz = zz[zz != 0]; k = int((zz > 0).sum()); nn = len(zz)
        f = k / nn if nn else np.nan; p = binomtest(k, nn, 0.5).pvalue if nn else np.nan; fs.append(f); ps.append(p)
        out["Q2"][str(sd)] = dict(n=nn, f=f, p=p, median_d_b=float(d.d_b.median()), median_d_null=float(d.d_null_med.median()), median_r_b=float(d.r_b.median()))
    fs, ps = np.array(fs), np.array(ps); medf = float(np.nanmedian(fs))
    out["Q2"]["verdict"] = "BOTTLENECKS NEARER EVENTS" if (medf >= 0.6 and ((ps < 0.05) & (fs > 0.5)).sum() >= 7) else ("FARTHER" if (medf <= 0.4 and ((ps < 0.05) & (fs < 0.5)).sum() >= 7) else "NO DIFFERENCE")
    out["Q2"]["median_f"] = medf
    aucs = []
    for sd in SEEDS:
        d = R[sd][R[sd].dT_b > 0.05]; op = d[(d.seg0_dT > 0.05) & d.pre_on_post].d_b.values; byp = d[~d.pre_on_post].d_b.values
        if len(op) >= 5 and len(byp) >= 5: auc = float(np.mean([(a < b) + 0.5 * (a == b) for a in op for b in byp]))
        else: auc = None
        out["Q3"][str(sd)] = dict(n_opened=int(len(op)), n_bypassed=int(len(byp)), auc=auc, med_d_opened=float(np.median(op)) if len(op) else None, med_d_bypassed=float(np.median(byp)) if len(byp) else None)
        aucs.append(auc)
    A = np.array([a for a in aucs if a is not None]); ninc = len(A); need = min(7, ninc)
    out["Q3"]["n_networks_included"] = ninc; out["Q3"]["median_auc"] = float(np.median(A)) if ninc else None
    out["Q3"]["verdict"] = "NOT EVALUABLE" if ninc == 0 else ("OPENED NEARER" if (np.median(A) >= 0.6 and (A > 0.5).sum() >= need) else ("BY-PASSED NEARER" if (np.median(A) <= 0.4 and (A < 0.5).sum() >= need) else "NO DIFFERENCE"))
    json.dump(out, open(OUTF, "x"), indent=1, default=float); Q.to_csv(os.path.join(OUTD, "field_counts.csv"), index=False); return out
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cmd"); ap.add_argument("--seeds", default=""); ap.add_argument("--np", type=int, default=2); a = ap.parse_args()
    if a.cmd == "run":
        S = [int(x) for x in a.seeds.split(",")]
        for s in S: assert not os.path.exists(os.path.join(OUTD, f"r{s}.json"))
        with Pool(a.np) as p: p.map(job, S)
    else:
        o = summary(); print(json.dumps({k: ({kk: (vv if not isinstance(vv, dict) else {q: vv[q] for q in vv if q in ('median', 'n_pos', 'n_neg', 'verdict', 'field_dlogD_rho', 'field_dlogT_rho', 'f', 'p', 'n', 'auc', 'n_opened', 'n_bypassed', 'median_d_b', 'median_d_null')}) for kk, vv in v.items()}) for k, v in o.items()}, indent=0, default=lambda x: round(float(x), 3))[:3500])
