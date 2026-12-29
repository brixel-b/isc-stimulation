"""bnd_checks_v1 (29 Dec 2026, DESCRIPTIVE; Bernard 12:32 "Yes"): two checks of whether the drained-edge model (bnd1) changes earlier results.
 check 1 (window): for every source-monitor pair of INJ1-1, INJ1-4, INJ2-4 with a usable registered fit window (out/windows/pairs.csv,
   usable_<epoch>, [ton, tend]), the largest |log10(dp_B / dp_A)| inside that window, model state pre' (before) or GK9o2m (after), each of the
   9 networks; A = closed edge (out/xh_curves_v1), B = drained edge (out/bnd1). Threshold set before running: if the 95th percentile over
   pairs x networks is below 0.02, the Theis/GRF window fits (xh_transient_v3, gk9c) are taken as unaffected.
 check 2 (pressurised length): the transient part of xh_mean_v5 (L_p1, L_p10 at 10, 100, 1000, 10000 s; sources INJ1-4, INJ1-1, INJ2-4;
   states pre' and GK9o2m; field rates; TR-BDF2) recomputed with the 160 m edge drained; compared with out/xh_mean_v5 (closed edge):
   pre and post medians over network x source and the median post - pre difference at 1e4 s, as xh_mean_v5_prepost_summary.csv.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B bnd_checks_v1.py lp <seed> (each seed); python3 -I -B bnd_checks_v1.py summary"""
import os, sys, json, glob, numpy as np, pandas as pd
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2", SITE_DX="0.25", TIME_SCHEME="trbdf2", OMP_NUM_THREADS="1").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
OUTD = os.path.join(EX, "out", "bnd_checks_v1"); os.makedirs(OUTD, exist_ok=True)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; SOURCES = ["inj1p4", "inj1p1", "inj2p4"]; TS = np.array([10.0, 100.0, 1000.0, 10000.0])
def lp(sd):
    fn = os.path.join(OUTD, f"lp_{sd}.json"); assert not os.path.exists(fn)
    import p2n_core as C
    from dfnhm.model import LinearTransient
    from dfnhm.qc import transient_qc, gate
    CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); lo, hi = X.min(0), X.max(0)
    edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
    bh = np.asarray(fw.S["bh"], bool); L = np.asarray(net.seg_len); nbm = ~bh
    grid = np.asarray(fw.grid(1.0, TS[-1], 12)); grid = np.unique(np.r_[grid, TS]); kts = [int(np.searchsorted(grid, t)) for t in TS]
    res = dict(seed=sd, times=TS.tolist(), sources={}, qc=[])
    for st, (b, s, post) in {"pre": (Z["b_pre"], Z["s_pre"], 0), "post": (Z["b_GK9o2m"], Z["s_GK9o2m"], 1)}.items():
        lt = LinearTransient(fw.m, b=b, s=s); free = lt.free
        for src in SOURCES:
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; w = int(net.wells[src])
            x = np.zeros(len(free)); qv = np.zeros(len(free)); qv[lt.pos[w]] = Q; d = res["sources"].setdefault(src, {}).setdefault(st, dict(Lp1=[], Lp10=[]))
            for k in range(1, len(grid)):
                x, _ = lt._step(grid[k] - grid[k - 1], x, qv)
                if k in kts:
                    dp = np.zeros(n); dp[free] = x; ds = dp[w]
                    for thr, key in ((0.01, "Lp1"), (0.1, "Lp10")): m = nbm & (dp[si] >= thr * ds) & (dp[sj] >= thr * ds); d[key].append(float(L[m].sum()))
            r = transient_qc(lt, grid, {w: Q}); r.update(src=src, state=st); res["qc"].append(r)
    gate(*res["qc"]); json.dump(res, open(fn, "x", encoding="utf-8"), indent=1, default=float); print(sd, "done", flush=True)
def summary():
    fs = os.path.join(OUTD, "summary.json"); assert not os.path.exists(fs); S = {}
    # check 1
    W = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); W = W[W.source.isin(SOURCES)]; rows = []
    A = {sd: np.load(os.path.join(EX, "out", "xh_curves_v1", f"c{sd}.npz")) for sd in SEEDS}; B = {sd: np.load(os.path.join(EX, "out", "bnd1", f"c{sd}.npz")) for sd in SEEDS}
    for r in W.itertuples():
        for ep, st in (("pre", "pre"), ("post", "GK9o2m")):
            if not bool(getattr(r, f"usable_{ep}")) or not np.isfinite(getattr(r, f"ton_{ep}")): continue
            a, b = float(getattr(r, f"ton_{ep}")), float(getattr(r, f"tend_{ep}"))
            for sd in SEEDS:
                key = f"{st}|{r.source}|{r.obs}"
                if key not in A[sd] or key not in B[sd]: continue
                t = A[sd][f"{st}|{r.source}|t"]; m = (t >= a) & (t <= b); ya, yb = A[sd][key][m], B[sd][key][m]; ok = (ya > 0) & (yb > 0)
                if ok.sum(): rows.append(dict(source=r.source, obs=r.obs, epoch=ep, seed=sd, t0=a, t1=b, max_abs_dlog=float(np.max(np.abs(np.log10(yb[ok] / ya[ok]))))))
    D = pd.DataFrame(rows); D.to_csv(os.path.join(OUTD, "window_check.csv"), index=False, encoding="utf-8")
    p95 = float(D.max_abs_dlog.quantile(0.95)); S["check1"] = dict(n=int(len(D)), n_pairs=int(D[["source", "obs", "epoch"]].drop_duplicates().shape[0]), median=float(D.max_abs_dlog.median()), p95=p95,
                                                                   max=float(D.max_abs_dlog.max()), by_source={s: float(D[D.source == s].max_abs_dlog.quantile(0.95)) for s in SOURCES},
                                                                   reading="WINDOW FITS UNAFFECTED" if p95 < 0.02 else "WINDOW FITS MAY BE AFFECTED")
    # check 2
    rows = []
    for sd in SEEDS:
        a = json.load(open(os.path.join(EX, "out", "xh_mean_v5", f"s{sd}.json"))); b = json.load(open(os.path.join(OUTD, f"lp_{sd}.json")))
        for src in SOURCES:
            if src not in a["sources"]: continue
            for key in ("Lp1", "Lp10"):
                for it, t in enumerate(TS):
                    ra = {st: a["sources"][src][st][key][it] for st in ("pre", "post")}; rb = {st: b["sources"][src][st][key][it] for st in ("pre", "post")}
                    rows.append(dict(seed=sd, source=src, metric=key, t=t, closed_pre=ra["pre"], closed_post=ra["post"], drained_pre=rb["pre"], drained_post=rb["post"]))
    E = pd.DataFrame(rows); E.to_csv(os.path.join(OUTD, "lp_check.csv"), index=False, encoding="utf-8"); S["check2"] = {}
    for key in ("Lp1", "Lp10"):
        for t in TS:
            u = E[(E.metric == key) & (E.t == t)]
            S["check2"][f"{key}_{int(t)}"] = dict(closed_pre=float(u.closed_pre.median()), closed_post=float(u.closed_post.median()), closed_diff=float((u.closed_post - u.closed_pre).median()),
                                                  drained_pre=float(u.drained_pre.median()), drained_post=float(u.drained_post.median()), drained_diff=float((u.drained_post - u.drained_pre).median()),
                                                  n_up_closed=int((u.closed_post > u.closed_pre).sum()), n_up_drained=int((u.drained_post > u.drained_pre).sum()), n=int(len(u)))
    S["qc"] = dict(all_ok=all(all(q["ok"] for q in json.load(open(f))["qc"]) for f in glob.glob(os.path.join(OUTD, "lp_*.json"))),
                   max_mass_err=max(q["rel_mass_error"] for f in glob.glob(os.path.join(OUTD, "lp_*.json")) for q in json.load(open(f))["qc"]))
    json.dump(S, open(fs, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
if __name__ == "__main__":
    if sys.argv[1] == "lp":
        for sd in [int(x) for x in sys.argv[2].split(",")]: lp(sd)
    else: summary()
