"""XS: synthesis of all pre/post cross-hole constant-rate tests. Pre-registration xs_prereg.md v2 (tag xs-prereg-20261216, approved
Bernard 16 Dec 14:01) + implementation amendment logged 16 Dec 14:50 (binning for t50, raw slices for A, asymptotic Kendall p in power).
Stage 1 (pre records only): pre metrics + power -> out/xs/power.json, written before any post record is read for XS.
Stage 2: post metrics, H1-H4, descriptive -> out/xs/result.json, out/xs/pairs_xs.csv. Refuses to overwrite.
Reuses FLD3 loading (fld3.load) and FLD3 pair table (out/fld3/pairs.csv: classes, post test, t*, sigma, q, A, seis_share).
usage (from dfnhm/examples): python3 field_analysis/xhole_synthesis/xs.py"""
import os, sys, json, itertools, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, EX)
import fld3 as F3                                      # chdir to EX on import
from scipy.ndimage import median_filter
from scipy.stats import kendalltau, wilcoxon, spearmanr, binomtest
OUT = os.environ.get("XS_OUT", os.path.join(EX, "out", "xs")); os.makedirs(OUT, exist_ok=True)
for f in ("power.json", "result.json", "pairs_xs.csv"): assert not os.path.exists(os.path.join(OUT, f)), f
SEED, NB = 20261216, 1000
PRIM = ["inj1p3", "inj1p4", "inj1p5", "inj2p3", "inj2p4", "inj2p5", "prp1p1", "prp1p2", "prp1p3"]; RC = ["inj1p1", "prp2p2", "inj1p2"]
if os.environ.get("XS_AMEND1"): PRIM = PRIM + ["prp2p2"]; RC = ["inj1p1", "inj1p2"]   # input amendment 1: PRP2-2 same rate (50/50)
if os.environ.get("XS_AMEND2R2"): PRIM = PRIM + ["prp2p2", "prp2p1", "sbh4p1"]; RC = ["inj1p1", "inj1p2", "inj2p1", "inj2p2", "prp3p2"]   # input amendment 2, revision 2 (existing sources keep their pairs)
if os.environ.get("XS_AMEND2R"): PRIM = PRIM + ["prp2p2", "inj1p2", "prp2p1", "sbh4p1"]; RC = ["inj1p1", "inj2p1", "inj2p2", "prp3p2"]   # input amendment 2, revision 1 (INJ1-1 keeps its long rate-changed pair)
if os.environ.get("XS_AMEND2"): PRIM = PRIM + ["prp2p2", "inj1p1", "inj1p2", "prp2p1", "sbh4p1"]; RC = ["inj2p1", "inj2p2", "prp3p2"]   # input amendment 2
T = pd.read_csv(os.path.join(os.environ.get("FLD3_OUT", os.path.join(EX, "out", "fld3")), "pairs.csv")); T["prim"] = T.source.isin(PRIM)
DA = os.path.join(EX, "..", "..", "data")
IC = pd.read_csv(f"{DA}/ISC_interval_coordinates.csv"); IC["key"] = IC.interval.str.replace(".", "", regex=False).str.lower(); IC = IC.set_index("key")
MID = {k: IC.loc[k, ["x_mid", "y_mid", "z_mid"]].values.astype(float) for k in IC.index if IC.loc[k, "kind"] == "monitoring"}
HSI = pd.read_csv(f"{DA}/hs_injection_points.csv")[["x", "y", "z"]].values.astype(float)
def segdist(P, a, b):
    ab = b - a; u = np.clip(((P - a) @ ab) / (ab @ ab), 0, 1); return np.linalg.norm(P - (a + u[:, None] * ab), axis=1)
T["r"] = [np.linalg.norm(MID[s] - MID[o]) if s in MID and o in MID else np.nan for s, o in zip(T.source, T.obs)]
T["segd_hs"] = [segdist(HSI, MID[s], MID[o]).min() if s in MID and o in MID else np.nan for s, o in zip(T.source, T.obs)]
CACHE = {}
def rec(camp, src, test, ob):
    k = (camp, src, test)
    if k not in CACHE: CACHE[k] = F3.load(camp, src, test)
    return CACHE[k][ob]
def binned(t, x, tstar):
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); b = max(1.0, tstar / 2000.0)
    if b <= 1.0: return t, x, 1.0
    i = np.floor(t / b).astype(int); g = pd.DataFrame({"i": i, "x": x}).groupby("i").x.median(); return (g.index.values + 0.5) * b, g.values, b
def cross(tb, xb, b, target):
    if not np.isfinite(target) or target <= 0: return np.nan
    w, h = max(1, round(60 / b)), max(1, round(120 / b)); base = np.median(xb[tb <= 30]) if (tb <= 30).any() else xb[0]
    ok = (median_filter(xb, size=w, mode="nearest") - base >= target).astype(int)
    if len(ok) < h: return np.nan
    c = np.convolve(ok, np.ones(h, int), "valid"); j = np.where(c == h)[0]; return float(tb[j[0]]) if len(j) else np.nan
def slice_boot(v, rng, n):
    L = len(v); blk = max(1, min(300, L // 3)); out = np.empty(n)
    for i in range(n):
        idx = np.concatenate([np.arange(s, min(s + blk, L)) for s in rng.integers(0, max(L - blk, 1), L // blk + 1)])[:L]; out[i] = np.median(v[idx])
    return out
def metrics(camp, r, rng, sigma, q):
    src, test = r.source, (r.source if camp == "pre" else r.post_test); t, x = rec(camp, src, test, r.obs); ts = r.tstar
    m = t <= ts; tt, xx = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m]))
    first, last = xx[tt <= 30], xx[tt >= 0.95 * ts]; A = float(np.median(last) - np.median(first))
    Ad = slice_boot(last, rng, NB) - slice_boot(first, rng, NB)
    tb, xb, b = binned(t, x, ts); t50 = cross(tb, xb, b, 0.5 * A); ta = cross(tb, xb, b, 3 * sigma + q)
    w = max(1, round(60 / b)); sm = median_filter(xb, size=w, mode="nearest"); res = xb - sm; n = len(xb); L = max(1, round(300 / b)); td = np.empty(NB)
    for i in range(NB):
        idx = np.concatenate([np.arange(s, min(s + L, n)) for s in rng.integers(0, max(n - L, 1), n // L + 1)])[:n]
        td[i] = cross(tb, sm + res[idx], b, 0.5 * Ad[i])
    return dict(A=A, Ad=Ad, t50=t50, t50d=td, ta=ta)
def resp(r, camp): return r[f"{camp}_3"] == "RESPONDS"
# ---------------- stage 1: pre metrics + power ----------------
rng = np.random.default_rng(SEED); PRE = {}
for r in T.itertuples():
    if resp(T.loc[r.Index], "pre"): PRE[r.Index] = metrics("pre", r, rng, r.pre_sigma, r.pre_q)
lg = lambda v: np.log10(v) if np.all(np.asarray(v) > 0) else np.where(np.asarray(v) > 0, np.log10(np.abs(np.asarray(v)) + 1e-300), np.nan)
B = T[(T.class_3 == "both") & T.prim]
pre_logD = {i: np.log10(T.r[i] ** 2 / (4 * PRE[i]["t50"])) for i in B.index if np.isfinite(PRE[i]["t50"])}
se_logD = {i: np.nanstd(np.log10(T.r[i] ** 2 / (4 * PRE[i]["t50d"]))) for i in pre_logD}
prng = np.random.default_rng([SEED, 1]); ids = list(pre_logD); n1 = len(ids); sdl = np.std([pre_logD[i] for i in ids]); se = np.array([se_logD[i] for i in ids])
pw = {}
for tau in (0.5, 0.7):
    rr = np.sin(np.pi * tau / 2); hit = 0
    for _ in range(500):
        z = prng.multivariate_normal([0, 0], [[1, rr], [rr, 1]], n1) * sdl; o0 = z[:, 0] + prng.normal(0, se); o1 = z[:, 1] + prng.normal(0, se)
        k = kendalltau(o0, o1); hit += (k.statistic >= 0.5) and (k.pvalue / 2 < 0.05) and (k.statistic > 0)
    pw[f"H1_tau{tau}"] = hit / 500
srcs = [T.source[i] for i in ids]
def signflip_p(d, groups):
    g = pd.Series(d).groupby(np.asarray(groups)).mean().values; obs = g.mean(); k = len(g)
    allm = [np.mean(g * np.array(s)) for s in itertools.product((1, -1), repeat=k)]; return float(np.mean(np.array(allm) >= obs - 1e-12))
for ratio in (1.5, 2.0):
    hit = 0
    for _ in range(500):
        d = np.log10(ratio) + prng.normal(0, np.sqrt(2) * se)
        hit += (wilcoxon(d, alternative="greater").pvalue < 0.05) and (signflip_p(d, srcs) < 0.05)
    pw[f"H2_ratio{ratio}"] = hit / 500
def logit_coef(X, y, it=30):
    Xc = np.c_[np.ones(len(y)), X]; b = np.zeros(Xc.shape[1])
    for _ in range(it):
        p = 1 / (1 + np.exp(-Xc @ b)); W = p * (1 - p) + 1e-9; H = Xc.T @ (Xc * W[:, None]) + 1e-6 * np.eye(Xc.shape[1]); b = b + np.linalg.solve(H, Xc.T @ (y - p))
    return b[1]
def perm_within(y, groups, rg):
    y2 = y.copy()
    for g in np.unique(groups):
        ii = np.where(groups == g)[0]; y2[ii] = rg.permutation(y[ii])
    return y2
H4 = T[T.prim & T.class_3.isin(["gained", "neither"])].copy()
zs = lambda v: (v - v.mean()) / v.std()
X4 = np.c_[zs(H4.seis_share.values), zs(np.log10(H4.segd_hs.values))]; G4 = H4.source.values; rate = float((H4.class_3 == "gained").mean())
from scipy.optimize import brentq
hit = 0
for _ in range(200):
    a0 = brentq(lambda a: np.mean(1 / (1 + np.exp(-(a + np.log(3) * X4[:, 0])))) - rate, -20, 20)
    ys = (prng.random(len(X4)) < 1 / (1 + np.exp(-(a0 + np.log(3) * X4[:, 0])))).astype(float)
    if ys.sum() == 0: continue
    c0 = logit_coef(X4, ys); cp = [logit_coef(X4, perm_within(ys, G4, prng)) for _ in range(1000)]
    hit += (np.sum(np.array(cp) >= c0) + 1) / 1001 < 0.05
pw["H4_OR3"] = hit / 200; pw["H4_descriptive"] = bool(pw["H4_OR3"] < 0.5); pw["n_H1"] = n1; pw["n_H4"] = int(len(H4)); pw["n_new_H4"] = int((H4.class_3 == "gained").sum())
json.dump(pw, open(os.path.join(OUT, "power.json"), "x"), indent=1); print("POWER", pw, flush=True)
# ---------------- stage 2: post metrics ----------------
POST = {}
for r in T.itertuples():
    if resp(T.loc[r.Index], "post"): POST[r.Index] = metrics("post", r, rng, r.post_sigma, r.post_q)
rows = []
for r in T.itertuples():
    d = dict(source=r.source, obs=r.obs, class_3=r.class_3, prim=r.prim, r=r.r, segd_hs=r.segd_hs, Qpre=r.Qpre, Qpost=r.Qpost)
    for c, M in (("pre", PRE), ("post", POST)):
        m = M.get(r.Index); d[f"{c}_A"] = m["A"] if m else np.nan; d[f"{c}_t50"] = m["t50"] if m else np.nan; d[f"{c}_ta"] = m["ta"] if m else np.nan
    if r.Index in PRE and r.Index in POST:
        a, b = PRE[r.Index], POST[r.Index]
        with np.errstate(all="ignore"):
            ds = np.log10(b["Ad"] / r.Qpost) - np.log10(a["Ad"] / r.Qpre); dd = np.log10(a["t50d"] / b["t50d"])
        d["dlog_s"] = np.log10(b["A"] / r.Qpost) - np.log10(a["A"] / r.Qpre) if a["A"] > 0 and b["A"] > 0 else np.nan
        d["dlog_D"] = np.log10(a["t50"] / b["t50"]) if np.isfinite(a["t50"]) and np.isfinite(b["t50"]) else np.nan
        d["dlog_s_lo"], d["dlog_s_hi"] = np.nanpercentile(ds, [2.5, 97.5]) if np.isfinite(ds).sum() > 100 else (np.nan, np.nan)
        d["dlog_D_lo"], d["dlog_D_hi"] = np.nanpercentile(dd, [2.5, 97.5]) if np.isfinite(dd).sum() > 100 else (np.nan, np.nan)
        d["se_log_s0"] = np.nanstd(np.log10(np.where(a["Ad"] > 0, a["Ad"], np.nan) / r.Qpre)); d["se_log_s1"] = np.nanstd(np.log10(np.where(b["Ad"] > 0, b["Ad"], np.nan) / r.Qpost))
    rows.append(d)
P = pd.DataFrame(rows)
def cls(lo, hi, up, dn):
    if not (np.isfinite(lo) and np.isfinite(hi)): return "ND"
    return up if lo > 0 else dn if hi < 0 else "UNCHANGED"
P["speed"] = [cls(l, h, "FASTER", "SLOWER") if c == "both" else "" for l, h, c in zip(P.get("dlog_D_lo", np.nan), P.get("dlog_D_hi", np.nan), P.class_3)]
P["strength"] = [cls(l, h, "STRONGER", "WEAKER") if c == "both" else "" for l, h, c in zip(P.get("dlog_s_lo", np.nan), P.get("dlog_s_hi", np.nan), P.class_3)]
P["logD_pre"] = np.log10(P.r ** 2 / (4 * P.pre_t50)); P["logD_post"] = np.log10(P.r ** 2 / (4 * P.post_t50))
P["log_s_pre"] = np.log10(P.pre_A.where(P.pre_A > 0) / P.Qpre)
res = dict(power=pw)
BP = P[(P.class_3 == "both") & P.prim]
# H1
h = BP.dropna(subset=["logD_pre", "logD_post"]); k = kendalltau(h.logD_pre, h.logD_post).statistic; hr = np.random.default_rng([SEED, 2])
kp = np.array([kendalltau(h.logD_pre, hr.permutation(h.logD_post.values)).statistic for _ in range(10000)]); p1 = float((np.sum(kp >= k) + 1) / 10001)
res["H1"] = dict(n=int(len(h)), tau=float(k), p_perm=p1, READING="SUPPORTED" if (p1 < 0.05 and k >= 0.5) else "PARTIAL" if p1 < 0.05 else "NOT SUPPORTED")
# H2
h2 = BP.dropna(subset=["dlog_D"]); d = h2.dlog_D.values; pw_ = float(wilcoxon(d, alternative="greater").pvalue); psf = signflip_p(d, h2.source.values)
bt = np.random.default_rng([SEED, 3]); bm = [np.median(bt.choice(d, len(d))) for _ in range(10000)]
res["H2"] = dict(n=int(len(d)), n_sources=int(h2.source.nunique()), median_ratio=float(10 ** np.median(d)), ratio_CI=[float(10 ** np.percentile(bm, 2.5)), float(10 ** np.percentile(bm, 97.5))],
                 p_wilcoxon=pw_, p_signflip=psf, READING="SUPPORTED" if (pw_ < 0.05 and psf < 0.05) else "NOT SUPPORTED")
# H3
h3 = BP.dropna(subset=["dlog_s", "log_s_pre", "se_log_s0", "se_log_s1"]); rho = float(spearmanr(h3.dlog_s, h3.log_s_pre).statistic); nr = np.random.default_rng([SEED, 4]); nul = []
for _ in range(1000):
    e0 = nr.normal(0, h3.se_log_s0.values); e1 = nr.normal(0, h3.se_log_s1.values); nul.append(spearmanr(e1 - e0, h3.log_s_pre.values + e0).statistic)
p3 = float((np.sum(np.array(nul) <= rho) + 1) / 1001)
res["H3"] = dict(n=int(len(h3)), rho=rho, null_p2_5=float(np.percentile(nul, 2.5)), null_median=float(np.median(nul)), p_lower=p3, READING="SUPPORTED" if rho < np.percentile(nul, 2.5) else "NOT SUPPORTED")
# H4
y4 = (H4.class_3 == "gained").values.astype(float); c0 = logit_coef(X4, y4); hr4 = np.random.default_rng([SEED, 5]); cp = np.array([logit_coef(X4, perm_within(y4, G4, hr4)) for _ in range(10000)])
p4 = float((np.sum(cp >= c0) + 1) / 10001)
res["H4"] = dict(n=int(len(y4)), n_new=int(y4.sum()), coef_seis_per_SD=float(c0), OR_per_SD=float(np.exp(c0)), p_perm=p4, descriptive=pw["H4_descriptive"],
                 READING=("DESCRIPTIVE (underpowered)" if pw["H4_descriptive"] else ("SUPPORTED" if p4 < 0.05 else "NOT SUPPORTED")))
# Holm
ps = {"H1": p1, "H2": max(pw_, psf), "H3": p3}
if not pw["H4_descriptive"]: ps["H4"] = p4
order = sorted(ps, key=ps.get); m = len(ps); holm = {}; run = 0
for i, kk in enumerate(order): run = max(run, min(1, (m - i) * ps[kk])); holm[kk] = run
res["holm"] = holm
# descriptive
def counts(D): return D.class_3.value_counts().to_dict()
res["descriptive"] = dict(
    mcnemar_all=dict(gained=int((P.class_3 == "gained").sum()), lost=int((P.class_3 == "lost").sum()), p=float(binomtest(int((P.class_3 == "gained").sum()), int(P.class_3.isin(["gained", "lost"]).sum())).pvalue)),
    mcnemar_primary=dict(gained=int(((P.class_3 == "gained") & P.prim).sum()), lost=int(((P.class_3 == "lost") & P.prim).sum()),
                         p=float(binomtest(int(((P.class_3 == "gained") & P.prim).sum()), int((P.class_3.isin(["gained", "lost"]) & P.prim).sum())).pvalue)),
    transitions_primary=counts(P[P.prim]), transitions_rate_changed=counts(P[~P.prim]),
    quadrants_primary=pd.crosstab(BP.speed, BP.strength).to_dict(), quadrants_rate_changed=pd.crosstab(P[(P.class_3 == "both") & ~P.prim].speed, P[(P.class_3 == "both") & ~P.prim].strength).to_dict(),
    median_dlog_D_rate_changed=float(P[(P.class_3 == "both") & ~P.prim].dlog_D.median()), median_dlog_s_primary=float(BP.dlog_s.median()),
    median_dlog_ta_primary=float(np.nanmedian(np.log10(BP.pre_ta / BP.post_ta))))
resc = []
for r in T[(T.class_3 == "gained") & ~T.prim].itertuples():
    a = r.post_A * r.Qpre / r.Qpost; thr = 3 * r.pre_sigma + r.pre_q; resc.append(dict(pair=f"{r.source}>{r.obs}", A_post_rescaled=a, pre_threshold=thr, survives=bool(a > thr)))
res["descriptive"]["rescaling_rate_changed_new"] = resc
lin = []
try:
    tests = {"inj1p1_c": 33.33, "inj1p1_a": 100.0, "inj1p1_d": 200.0}; Dd = {k: F3.load("post", "inj1p1", k) for k in tests}
    tw = min(max(v[next(iter(v))][0]) for v in Dd.values())
    for ob in sorted(set.intersection(*[set(v) for v in Dd.values()]) - {"inj1p1"}):
        vals = {}
        for kk, Q in tests.items():
            t, x = Dd[kk][ob]; m = t <= tw; x = np.nan_to_num(x[m], nan=np.nanmedian(x[m])); t = t[m]; vals[kk] = float((np.median(x[t >= 0.95 * tw]) - np.median(x[t <= 30])) / Q)
        v = np.array(list(vals.values())); lin.append(dict(obs=ob, **vals, max_over_min=float(v.max() / v.min()) if np.all(v > 0) else None))
    res["descriptive"]["inj1p1_linearity"] = dict(window_s=float(tw), per_observer=lin)
except Exception as e:
    res["descriptive"]["inj1p1_linearity"] = dict(error=repr(e))
P.to_csv(os.path.join(OUT, "pairs_xs.csv"), index=False); json.dump(res, open(os.path.join(OUT, "result.json"), "x"), indent=1, default=float)
print(json.dumps({k: v for k, v in res.items() if k != "descriptive"}, indent=1, default=float)); print(json.dumps(res["descriptive"], indent=1, default=float)[:5000])
