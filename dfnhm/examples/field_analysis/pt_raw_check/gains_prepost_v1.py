"""gains_prepost_v1 (28 Dec 2026, DESCRIPTIVE): pre/post transmissivity gains of the six stimulated intervals with pre and post pulse
tests analysed identically (out/pre_pt_v1.csv, out/post_pt_all_v4.csv; same Python CBP/Neuzil model).
Interval log T = mean over tests. Uncertainty per campaign = max(scatter s.e. = sd/sqrt(n), fit s.e. = rms half-width of the 2x-misfit
T range / sqrt(n)); gain s.e. = sqrt(se_pre^2 + se_post^2). Two test selections: all tests; well-constrained tests only (2x-misfit
range <= 0.6 log, alpha not at a bound, range not at the search edge); an interval with no well-constrained test keeps all its tests
and is flagged. Compared with the values used in the paper (out/additive_model_v1.json).
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/gains_prepost_v1.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT)]
from paths import OUT
import numpy as np, pandas as pd
from scipy import stats
OCSV = OUT / "gains_prepost_v1.csv"; OJ = OUT / "gains_prepost_v1.json"; assert not OCSV.exists() and not OJ.exists()
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
PRE = pd.read_csv(OUT / "pre_pt_v1.csv"); POST = pd.read_csv(OUT / "post_pt_all_v4.csv")
M = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]; USED = dict(zip(M["intervals"], zip(M["logT0"], M["G_original"])))
def good(df): return (df.width <= 0.6) & ~df.alpha_at_bound & ~df.at_edge
def camp(df):
    n = len(df); hw = (df.logT_hi - df.logT_lo) / 2
    sd = df.logT_fit.std(ddof=1) if n > 1 else np.nan
    se = np.nanmax([sd / np.sqrt(n) if n > 1 else 0, np.sqrt(np.mean(hw ** 2)) / np.sqrt(n)])
    return df.logT_fit.mean(), se, n
rows = []
for sel in ("all", "good"):
    for iv in IV:
        a, b = PRE[PRE.interval == iv], POST[POST.interval == iv]; flag = []
        if sel == "good":
            ga, gb = a[good(a)], b[good(b)]
            if len(ga): a = ga
            else: flag.append("pre: none well constrained")
            if len(gb): b = gb
            else: flag.append("post: none well constrained")
        x0, s0, n0 = camp(a); x1, s1, n1 = camp(b)
        rows.append(dict(selection=sel, interval=iv, logT0=x0, se0=s0, n0=n0, logT1=x1, se1=s1, n1=n1, G=x1 - x0, seG=np.hypot(s0, s1),
                         logT0_used=USED[iv][0], G_used=USED[iv][1], flag="; ".join(flag)))
R = pd.DataFrame(rows); R.to_csv(OCSV, index=False, encoding="utf-8")
C = 9810 / (12 * 1.2e-3); out = {}
for sel in ("all", "good"):
    S = R[R.selection == sel]; x, g, w = S.logT0.values, S.G.values, 1 / S.seG.values ** 2
    r = stats.linregress(x, g); X = np.c_[np.ones_like(x), x]; beta = np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (w * g))
    covw = np.linalg.inv(X.T @ (w[:, None] * X))
    b0 = np.cbrt(10 ** x / C) * 1e6; db = b0 * (10 ** (g / 3) - 1)
    out[sel] = dict(ols_slope=r.slope, ols_se=r.stderr, R2=r.rvalue ** 2, p=r.pvalue, wls_slope=beta[1], wls_se=float(np.sqrt(covw[1, 1])),
                    db_um=[round(float(v), 1) for v in db], G=[round(float(v), 3) for v in g], seG=[round(float(v), 3) for v in S.seG])
    r2 = stats.linregress(np.delete(x, 0), np.delete(g, 0)); out[sel]["ols_slope_without_inj1p1"] = r2.slope; out[sel]["ols_se_without_inj1p1"] = r2.stderr
OJ.write_text(json.dumps(out, indent=1), encoding="utf-8")
pd.set_option("display.width", 200); print(R.round(3).to_string()); print(json.dumps(out, indent=1))
