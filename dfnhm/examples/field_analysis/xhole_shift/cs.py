"""CS: before/after changes in T, S, D by curve shifting (plan cs_prereg.md, tag cs-prereg-20261221).
usage (repository root):
  python3 dfnhm/examples/field_analysis/xhole_shift/cs.py check          -> synthetic implementation check (stop if it fails)
  python3 dfnhm/examples/field_analysis/xhole_shift/cs.py run <variant>  -> variant main or S2 (dp only); S1, S3 are filters of main
Outputs in out/cs/ (refuses to overwrite)."""
import os, hashlib, sys, json, numpy as np, pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "xhole_refit")); import xr
from scipy.special import exp1
OUT = os.environ.get("CS_OUT", f"{xr.ROOT}/out/cs");  # audit fix 22 Dec: new folder for the rerun
GRID = np.round(np.arange(-2, 2.0001, 0.005), 3); NBOOT = 500; SEED = 20261221; BLK = 300
MIN_OVERLAP = 1.0   # amendment 1 (was 0.5)


def prep_xy(t, x, Q):
    """binned, rate-normalised record, derivative, usable masks (plan: data and processing)."""
    sig, q = xr.noise(t, x); thr = (5 * sig + q) / Q; m = t > 0
    tb, pb = xr.logbin(t[m], x[m] / Q); db = xr.bourdet(tb, pb) if len(tb) > 2 else np.full(len(tb), np.nan)
    above = pb > thr; start = None
    for i in range(len(tb) - 2):
        if tb[i] >= 10 and above[i] and above[i + 1] and above[i + 2]: start = i; break
    up = np.zeros(len(tb), bool)
    if start is not None: up[start:] = above[start:]
    ud = up & np.isfinite(db) & (db > thr)
    return dict(t=tb, p=pb, d=db, up=up, ud=ud, sig=sig, q=q)


def estimate(pre, post, use_deriv=True):
    lt0p, lp0 = np.log10(pre["t"][pre["up"]]), np.log10(pre["p"][pre["up"]])
    lt0d, ld0 = np.log10(pre["t"][pre["ud"]]), np.log10(pre["d"][pre["ud"]])
    lt1p, lp1 = np.log10(post["t"][post["up"]]), np.log10(post["p"][post["up"]])
    lt1d, ld1 = np.log10(post["t"][post["ud"]]), np.log10(post["d"][post["ud"]])
    mis = np.full(len(GRID), np.inf); cc = np.full(len(GRID), np.nan); ov = np.zeros(len(GRID))
    if len(lt0p) < 2 or len(lt1p) < 2: return None
    for k, a in enumerate(GRID):
        s = lt1p + a; m = (s >= lt0p.min()) & (s <= lt0p.max())
        if m.sum() < 6: continue   # amendment 2: no overlap restriction on the search
        ov[k] = s[m].max() - s[m].min(); res = lp1[m] - np.interp(s[m], lt0p, lp0)
        if use_deriv and len(lt0d) >= 2 and len(lt1d):
            sd = lt1d + a; md = (sd >= lt0d.min()) & (sd <= lt0d.max())
            if md.any(): res = np.r_[res, ld1[md] - np.interp(sd[md], lt0d, ld0)]
        cc[k] = -res.mean(); mis[k] = np.sqrt(np.mean((res - res.mean()) ** 2))
    if not np.isfinite(mis).any(): return None
    k = int(np.argmin(mis)); a = GRID[k]; far = np.abs(GRID - a) > 0.5
    if ov[k] < MIN_OVERLAP: return None   # amendment 2: judged at the best shift
    amb = bool(np.any(mis[far] <= 1.1 * mis[k]))
    shape = "SAME" if mis[k] <= 0.05 else "SIMILAR" if mis[k] <= 0.10 else "CHANGED"
    return dict(dlogD=float(a), dlogT=float(cc[k]), dlogS=float(cc[k] - a), misfit=float(mis[k]), ambiguous=amb, shape=shape)


def boot_series(t, x, rng):
    x = np.nan_to_num(x, nan=np.nanmedian(x)); sm = pd.Series(x).rolling(60, center=True, min_periods=1).median().values; r = x - sm; n = len(x)
    idx = np.concatenate([np.arange(s, s + BLK) for s in rng.integers(0, max(n - BLK, 1), n // BLK + 1)])[:n]
    return sm + r[np.clip(idx, 0, n - 1)]


def one_pair(args):
    row, use_deriv, nboot = args
    raw = {c: xr.load(c, row.source, row.pre_test if c == "pre" else row.post_test, row.obs) for c in ("pre", "post")}
    Q = {"pre": row.Qpre, "post": row.Qpost}; P = {c: prep_xy(*raw[c], Q[c]) for c in raw}
    e = estimate(P["pre"], P["post"], use_deriv); o = dict(source=row.source, obs=row.obs, r=row.r, Qpre=row.Qpre, Qpost=row.Qpost)
    if e is None: o.update(determinable=False); return o, None
    o.update(determinable=True, **e); rng = np.random.default_rng([SEED, int.from_bytes(hashlib.sha256(f"{row.source}|{row.obs}".encode()).digest()[:4], "big") % 2**31]); B = []  # audit fix 22 Dec: seed from sha256; hash() is randomised per process
    for _ in range(nboot):
        Pb = {c: prep_xy(raw[c][0], boot_series(*raw[c], rng), Q[c]) for c in raw}; eb = estimate(Pb["pre"], Pb["post"], use_deriv)
        if eb: B.append((eb["dlogD"], eb["dlogT"], eb["dlogS"]))
    B = np.array(B)
    if len(B):
        for j, k in enumerate(("dlogD", "dlogT", "dlogS")): o[f"{k}_lo"], o[f"{k}_hi"] = np.percentile(B[:, j], [2.5, 97.5])
    o["n_boot"] = len(B); return o, B


def check():
    os.makedirs(OUT, exist_ok=True); G = f"{OUT}/check.csv"; assert not os.path.exists(G)
    sig = float(np.median([xr.noise(*xr.load(c, r.source, r.pre_test if c == "pre" else r.post_test, r.obs))[0]
                           for _, r in xr.V.iterrows() for c in ("pre", "post")]))
    rng = np.random.default_rng(SEED); t = np.arange(1, 30001, 1.0); Q = 50.0; C = 5.0; rows = []
    for model in ("theis", "bounded"):
        for tc in (300.0, 3000.0):
            for dT in (-0.3, 0.0, 0.5):
                for dD in (-0.5, 0.0, 0.7):
                    def resp(Cx, tcx): return Cx * (exp1(tcx / t) - (exp1(4 * tcx / t) if model == "bounded" else 0))
                    x0 = resp(C, tc) + rng.normal(0, sig, t.size); x1 = resp(C / 10 ** dT, tc / 10 ** dD) + rng.normal(0, sig, t.size)
                    e = estimate(prep_xy(t, x0, Q), prep_xy(t, x1, Q))
                    rows.append(dict(model=model, tc=tc, true_dT=dT, true_dD=dD, est_dT=e["dlogT"] if e else np.nan, est_dD=e["dlogD"] if e else np.nan,
                                     shape=e["shape"] if e else "ND", misfit=e["misfit"] if e else np.nan))
    g = pd.DataFrame(rows); g.to_csv(G, index=False)
    ok = (np.abs(g.est_dT - g.true_dT) <= 0.05) & (np.abs(g.est_dD - g.true_dD) <= 0.05) & (g["shape"] == "SAME")
    print(g.round(3).to_string()); print(f"noise sigma used {sig:.4f} kPa; CHECK: {int(ok.sum())}/{len(g)} ->", "PASS" if ok.all() else "FAIL")


def check2():
    """Amendment 1: same synthetic cases; determinable ones must be recovered, not-determinable ones must truly overlap < 1.0 cycle."""
    G = f"{OUT}/check2.csv"; assert not os.path.exists(G)
    sig = float(np.median([xr.noise(*xr.load(c, r.source, r.pre_test if c == "pre" else r.post_test, r.obs))[0]
                           for _, r in xr.V.iterrows() for c in ("pre", "post")]))
    rng = np.random.default_rng(SEED); t = np.arange(1, 30001, 1.0); Q = 50.0; C = 5.0; rows = []
    for model in ("theis", "bounded"):
        for tc in (300.0, 3000.0):
            for dT in (-0.3, 0.0, 0.5):
                for dD in (-0.5, 0.0, 0.7):
                    def resp(Cx, tcx): return Cx * (exp1(tcx / t) - (exp1(4 * tcx / t) if model == "bounded" else 0))
                    P0 = prep_xy(t, resp(C, tc) + rng.normal(0, sig, t.size), Q); P1 = prep_xy(t, resp(C / 10 ** dT, tc / 10 ** dD) + rng.normal(0, sig, t.size), Q)
                    e = estimate(P0, P1); lt0 = np.log10(P0["t"][P0["up"]]); lt1 = np.log10(P1["t"][P1["up"]])
                    ov = float(np.ptp(np.clip(lt1 + dD, lt0.min(), lt0.max()))) if len(lt0) and len(lt1) else 0.0
                    rows.append(dict(model=model, tc=tc, true_dT=dT, true_dD=dD, true_overlap=ov, est_dT=e["dlogT"] if e else np.nan,
                                     est_dD=e["dlogD"] if e else np.nan, shape=e["shape"] if e else "ND"))
    g = pd.DataFrame(rows); g.to_csv(G, index=False); det = g["shape"] != "ND"
    ok_det = ((np.abs(g.est_dT - g.true_dT) <= 0.05) & (np.abs(g.est_dD - g.true_dD) <= 0.05) & (g["shape"] == "SAME"))[det]
    ok_nd = (g.true_overlap < 1.0)[~det]
    print(g.round(3).to_string()); print(f"CHECK2: determinable {int(det.sum())}, recovered {int(ok_det.sum())}; not determinable {int((~det).sum())}, "
          f"truly < 1 cycle {int(ok_nd.sum())} ->", "PASS" if ok_det.all() and ok_nd.all() else "FAIL")


def check3():
    """Amendment 2: no wrong estimate among the synthetic cases declared determinable."""
    G = f"{OUT}/check3.csv"; assert not os.path.exists(G)
    sig = float(np.median([xr.noise(*xr.load(c, r.source, r.pre_test if c == "pre" else r.post_test, r.obs))[0]
                           for _, r in xr.V.iterrows() for c in ("pre", "post")]))
    rng = np.random.default_rng(SEED); t = np.arange(1, 30001, 1.0); Q = 50.0; C = 5.0; rows = []
    for model in ("theis", "bounded"):
        for tc in (300.0, 3000.0):
            for dT in (-0.3, 0.0, 0.5):
                for dD in (-0.5, 0.0, 0.7):
                    def resp(Cx, tcx): return Cx * (exp1(tcx / t) - (exp1(4 * tcx / t) if model == "bounded" else 0))
                    e = estimate(prep_xy(t, resp(C, tc) + rng.normal(0, sig, t.size), Q), prep_xy(t, resp(C / 10 ** dT, tc / 10 ** dD) + rng.normal(0, sig, t.size), Q))
                    rows.append(dict(model=model, tc=tc, true_dT=dT, true_dD=dD, est_dT=e["dlogT"] if e else np.nan, est_dD=e["dlogD"] if e else np.nan, shape=e["shape"] if e else "ND"))
    g = pd.DataFrame(rows); g.to_csv(G, index=False); det = g["shape"] != "ND"
    ok = ((np.abs(g.est_dT - g.true_dT) <= 0.05) & (np.abs(g.est_dD - g.true_dD) <= 0.05) & (g["shape"] == "SAME"))[det]
    print(f"CHECK3: determinable {int(det.sum())}, correct {int(ok.sum())}, not determinable {int((~det).sum())} ->", "PASS" if ok.all() else "FAIL")


def run(variant):
    os.makedirs(f"{OUT}/boot", exist_ok=True); P = f"{OUT}/pairs_{variant}.csv"; assert not os.path.exists(P)
    with Pool(2) as pool: res = pool.map(one_pair, [(r, variant != "S2", NBOOT) for _, r in xr.V.iterrows()])
    d = pd.DataFrame([o for o, _ in res])
    for (o, B) in res:
        if B is not None: np.save(f"{OUT}/boot/{variant}_{o['source']}_{o['obs']}.npy", B)
    d["usable"] = d.determinable.fillna(False) & ~d.get("ambiguous", False).fillna(True).astype(bool) & d["shape"].isin(["SAME", "SIMILAR"])
    d.to_csv(P, index=False); json.dump(xr.used, open(f"{OUT}/raw_files_{variant}.sha256.json", "w"), indent=1)
    print(variant, "pairs", len(d), "determinable", int(d.determinable.sum()), "ambiguous", int(d.ambiguous.fillna(False).sum()),
          "shape", d["shape"].value_counts().to_dict(), "usable", int(d.usable.sum()))


if __name__ == "__main__":
    {"check": check, "check2": check2, "check3": check3}.get(sys.argv[1], lambda: run(sys.argv[2]))()
