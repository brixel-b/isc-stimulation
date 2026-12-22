"""XS-2: transmission ratio R = A_obs / A_src (pre-registration xs2_prereg.md, tag xs2-prereg-20261216).
Implementation note (fixed before running): XS did not store its A_obs bootstrap draws, so A_obs draws are regenerated here with the
same slice block bootstrap and seed [20261216, 6]; A_src draws seed [20261216, 7]. Point values of A_obs are XS's (pairs_xs.csv).
usage (from dfnhm/examples): python3 field_analysis/xhole_synthesis/xs2.py  -> out/xs2/result.json, out/xs2/pairs_xs2.csv"""
import os, sys, json, itertools, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, EX)
import fld3 as F3
from scipy.stats import wilcoxon, spearmanr
OUT = os.environ.get("XS2_OUT", os.path.join(EX, "out", "xs2")); os.makedirs(OUT, exist_ok=True)
for f in ("result.json", "pairs_xs2.csv"): assert not os.path.exists(os.path.join(OUT, f)), f
SEED, NB = 20261216, 1000
P = pd.read_csv(os.path.join(os.environ.get("XS_OUT", os.path.join(EX, "out", "xs")), "pairs_xs.csv")); T = pd.read_csv(os.path.join(os.environ.get("FLD3_OUT", os.path.join(EX, "out", "fld3")), "pairs.csv"))
P = P.merge(T[["source", "obs", "post_test", "tstar"]], on=["source", "obs"])
CACHE = {}
def rec(camp, src, test, ch):
    k = (camp, src, test)
    if k not in CACHE: CACHE[k] = F3.load(camp, src, test)
    return CACHE[k][ch]
def slices(t, x, ts):
    m = t <= ts; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); return x[t <= 30], x[t >= 0.95 * ts]
def slice_boot(v, rng, n):
    L = len(v); blk = max(1, min(300, L // 3)); out = np.empty(n)
    for i in range(n):
        idx = np.concatenate([np.arange(s, min(s + blk, L)) for s in rng.integers(0, max(L - blk, 1), L // blk + 1)])[:L]; out[i] = np.median(v[idx])
    return out
ro, rs = np.random.default_rng([SEED, 6]), np.random.default_rng([SEED, 7])
B = P[P.class_3 == "both"].copy(); rows = []
for r in B.itertuples():
    d = dict(source=r.source, obs=r.obs, prim=r.prim)
    draws = {}
    for c, test, Q in (("pre", r.source, r.Qpre), ("post", r.post_test, r.Qpost)):
        f0, l0 = slices(*rec(c, r.source, test, r.obs), r.tstar); fs, ls = slices(*rec(c, r.source, test, r.source), r.tstar)
        Ao, As = float(np.median(l0) - np.median(f0)), float(np.median(ls) - np.median(fs))
        d[f"{c}_Asrc"] = As; d[f"{c}_R"] = Ao / As if As > 0 else np.nan
        draws[c] = (slice_boot(l0, ro, NB) - slice_boot(f0, ro, NB)) / (slice_boot(ls, rs, NB) - slice_boot(fs, rs, NB))
        d[f"{c}_src_s"] = As / Q
    with np.errstate(all="ignore"):
        dd = np.log10(np.where(draws["post"] > 0, draws["post"], np.nan)) - np.log10(np.where(draws["pre"] > 0, draws["pre"], np.nan))
        d["se_log_R0"] = np.nanstd(np.log10(np.where(draws["pre"] > 0, draws["pre"], np.nan))); d["se_log_R1"] = np.nanstd(np.log10(np.where(draws["post"] > 0, draws["post"], np.nan)))
    d["dlog_R"] = np.log10(d["post_R"] / d["pre_R"]) if d["pre_R"] > 0 and d["post_R"] > 0 else np.nan
    d["dlog_R_lo"], d["dlog_R_hi"] = np.nanpercentile(dd, [2.5, 97.5]) if np.isfinite(dd).sum() > 100 else (np.nan, np.nan)
    d["dlog_src_s"] = np.log10(d["post_src_s"] / d["pre_src_s"]) if d["pre_src_s"] > 0 and d["post_src_s"] > 0 else np.nan
    rows.append(d)
R = pd.DataFrame(rows).merge(B[["source", "obs", "dlog_D", "dlog_D_lo", "dlog_D_hi", "dlog_s", "speed"]], on=["source", "obs"])
R["Rchange"] = ["UP" if lo > 0 else "DOWN" if hi < 0 else ("UNCHANGED" if np.isfinite(lo) else "ND") for lo, hi in zip(R.dlog_R_lo, R.dlog_R_hi)]
def signflip_p2(d, groups):
    g = pd.Series(d).groupby(np.asarray(groups)).mean().values; obs = abs(g.mean())
    allm = [abs(np.mean(g * np.array(s))) for s in itertools.product((1, -1), repeat=len(g))]; return float(np.mean(np.array(allm) >= obs - 1e-12))
RP = R[R.prim]; h5 = RP.dropna(subset=["dlog_R"]); d = h5.dlog_R.values
pw, psf = float(wilcoxon(d).pvalue), signflip_p2(d, h5.source.values); bt = np.random.default_rng([SEED, 8]); bm = [np.median(bt.choice(d, len(d))) for _ in range(10000)]
med = float(np.median(d)); rd5 = ("INCREASED" if med > 0 else "DECREASED") if (pw < 0.05 and psf < 0.05) else "NO SHIFT"
res = dict(H5=dict(n=int(len(d)), n_sources=int(h5.source.nunique()), median_ratio=float(10 ** med), ratio_CI=[float(10 ** np.percentile(bm, 2.5)), float(10 ** np.percentile(bm, 97.5))],
                   p_wilcoxon=pw, p_signflip=psf, READING=rd5))
h6 = RP.dropna(subset=["dlog_R", "pre_R", "se_log_R0", "se_log_R1"]); x6 = np.log10(h6.pre_R.values); rho = float(spearmanr(h6.dlog_R, x6).statistic); nr = np.random.default_rng([SEED, 9]); nul = []
for _ in range(1000):
    e0, e1 = nr.normal(0, h6.se_log_R0.values), nr.normal(0, h6.se_log_R1.values); nul.append(spearmanr(e1 - e0, x6 + e0).statistic)
p6 = float((np.sum(np.array(nul) <= rho) + 1) / 1001)
res["H6"] = dict(n=int(len(h6)), rho=rho, null_p2_5=float(np.percentile(nul, 2.5)), p_lower=p6, READING="SUPPORTED" if rho < np.percentile(nul, 2.5) else "NOT SUPPORTED")
ps = {"H5": max(pw, psf), "H6": p6}; o = sorted(ps, key=ps.get); run = 0; holm = {}
for i, k in enumerate(o): run = max(run, min(1, (len(ps) - i) * ps[k])); holm[k] = run
res["holm"] = holm
src = RP.groupby("source").dlog_src_s.first().to_dict()
q = RP[RP.speed.isin(["FASTER", "SLOWER", "UNCHANGED"])]
res["descriptive"] = dict(source_dlog_As_over_Q_primary=src, quadrants_speed_x_R=pd.crosstab(q.speed, q.Rchange).to_dict(),
                          rho_dlogD_dlogs=float(spearmanr(RP.dlog_D, RP.dlog_s, nan_policy="omit").statistic), rho_dlogD_dlogR=float(spearmanr(RP.dlog_D, RP.dlog_R, nan_policy="omit").statistic),
                          rate_changed_median_dlog_R=float(R[~R.prim].dlog_R.median()), rate_changed_n=int(R[~R.prim].dlog_R.notna().sum()),
                          rate_changed_source_dlog_As_over_Q=R[~R.prim].groupby("source").dlog_src_s.first().to_dict())
R.to_csv(os.path.join(OUT, "pairs_xs2.csv"), index=False); json.dump(res, open(os.path.join(OUT, "result.json"), "x"), indent=1)
print(json.dumps(res, indent=1))
