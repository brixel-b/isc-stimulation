"""gains_prepost_v3 (29 Dec 2026, DESCRIPTIVE; rules in gains_prepost_v3_amend.md + addendum 1, logged before running):
gains_prepost_v2 unchanged, run on three test sets of the post campaign:
  base     = the v2 tests (identity check: must reproduce out/gains_prepost_v2.csv),
  added    = base + pt_inj1p2_n1, pt_inj1p1_n1, pt_inj1p1_n2 (out/post_pt_added_v1.csv, all-points fits) -> v3 of record (descriptive),
  added_bR = added with pt_inj1p2_b replaced by pt_inj1p2_bR (rebuilt from the logger; v2 record starts one sample after the peak).
Also 'added_resampled': added tests fitted on 29 log-resampled points (sensitivity).
usage (repository root): python3 -I -B dfnhm/examples/field_analysis/pt_raw_check/gains_prepost_v3.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT)]
from paths import OUT, FIELD_DATA
import numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar
OCSV = OUT / "gains_prepost_v3.csv"; OTEST = OUT / "gains_prepost_v3_tests.csv"; OJ = OUT / "gains_prepost_v3.json"
for f in (OCSV, OTEST, OJ): assert not f.exists(), f"{f} exists: outputs are never overwritten"
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
UNMATCHED = {"pt_inj1p1_a", "pt_inj1p1_o", "pt_inj1p3_a", "pt_inj1p5_e"}
PRE = pd.read_csv(OUT / "pre_pt_v1.csv"); POST = pd.read_csv(OUT / "post_pt_all_v4.csv"); ADD = pd.read_csv(OUT / "post_pt_added_v1.csv")
S = pd.read_csv(FIELD_DATA / "post_pt_mar2017" / "posths_pt_summary.txt", sep="\t", encoding="utf-8"); S.columns = [c.strip() for c in S.columns]
S = S.set_index("test")
PRE = PRE.assign(campaign="pre", H1=PRE.H_first, VoverDp=PRE.vs * PRE.ceff)
POST = POST.assign(campaign="post", H1=POST.H_at_1s, VoverDp=[S.loc[t, "shut_in_v"] / (S.loc[t, "dp"] * 1e3) for t in POST.test])
cols = ["campaign", "interval", "test", "logT_fit", "logT_lo", "logT_hi", "width", "at_edge", "alpha_at_bound", "log_alpha", "H1", "vs", "ceff", "VoverDp"]
def added(mode, names):
    a = ADD[(ADD["mode"] == mode) & ADD.test.isin(names)].copy()
    return a.assign(campaign="post", H1=a.H_at_1s, vs=1.0, ceff=a.VoverDp, width=a.logT_hi - a.logT_lo)[cols]
NEW = ["pt_inj1p2_n1", "pt_inj1p1_n1", "pt_inj1p1_n2"]
SETS = {"base": pd.concat([PRE[cols], POST[cols]], ignore_index=True),
        "added": pd.concat([PRE[cols], POST[cols], added("all", NEW)], ignore_index=True),
        "added_bR": pd.concat([PRE[cols], POST[cols][POST.test != "pt_inj1p2_b"], added("all", NEW + ["pt_inj1p2_bR"])], ignore_index=True),
        "added_resampled": pd.concat([PRE[cols], POST[cols], added("resampled", NEW)], ignore_index=True)}

def prep(T):
    T = T.copy(); T["dlog_storage_fix"] = np.log10(T.VoverDp / (T.vs * T.ceff))
    for c in ("logT_fit", "logT_lo", "logT_hi"): T[c + "_m"] = T[c] + T.dlog_storage_fix
    gref = T[T.campaign == "pre"].groupby("interval").VoverDp.apply(lambda v: float(np.exp(np.mean(np.log(v)))))
    T["dlog_to_fixed"] = -np.log10(T.VoverDp / T.interval.map(gref))
    for c in ("logT_fit", "logT_lo", "logT_hi"): T[c + "_f"] = T[c + "_m"] + T.dlog_to_fixed
    T["excl_edge"] = T.at_edge; T["excl_alpha_upper"] = T.alpha_at_bound & (T.log_alpha > 0); T["excl_unresolved"] = T.H1 < 0.2
    T["excluded"] = T.excl_edge | T.excl_alpha_upper | T.excl_unresolved; T["unmatched"] = T.test.isin(UNMATCHED)
    return T

def camp(df, s):
    x = df["logT_fit" + s]; n = len(df); hw = (df["logT_hi" + s] - df["logT_lo" + s]) / 2
    sd = x.std(ddof=1) if n > 1 else np.nan
    return float(x.mean()), float(np.nanmax([sd / np.sqrt(n) if n > 1 else 0, np.sqrt(np.mean(hw ** 2)) / np.sqrt(n)])), n

rows, tests = [], []
for tset, T0 in SETS.items():
    T = prep(T0); tests.append(T.assign(test_set=tset))
    for sel in ("rule", "rule_no_unmatched", "all"):
        for comp, s in (("measured", "_m"), ("fixed", "_f")):
            for iv in IV:
                r = dict(test_set=tset, selection=sel, compliance=comp, interval=iv); flag = []
                for cp in ("pre", "post"):
                    d = T[(T.interval == iv) & (T.campaign == cp)]
                    if sel != "all":
                        k = d[~d.excluded & ~(d.unmatched if sel == "rule_no_unmatched" else False)]
                        if len(k): d = k
                        else: flag.append(f"{cp}: no test passes, all kept")
                    m, se, n = camp(d, s); r.update({f"logT_{cp}": m, f"se_{cp}": se, f"n_{cp}": n, f"tests_{cp}": " ".join(d.test)})
                r.update(G=r["logT_post"] - r["logT_pre"], seG=float(np.hypot(r["se_pre"], r["se_post"])), flag="; ".join(flag)); rows.append(r)
R = pd.DataFrame(rows)
V2 = pd.read_csv(OUT / "gains_prepost_v2.csv"); B = R[R.test_set == "base"].reset_index(drop=True)
assert np.allclose(B[["logT_pre", "logT_post", "G", "seG"]].values, V2[["logT_pre", "logT_post", "G", "seG"]].values) and (B.tests_post == V2.tests_post).all(), "identity check with v2 failed"
pd.concat(tests).to_csv(OTEST, index=False, encoding="utf-8"); R.to_csv(OCSV, index=False, encoding="utf-8")

RG = 1000 * 9.81; MU = {"mu1.0e-3": 1e-3, "mu1.2e-3": 1.2e-3}
out = dict(note=__doc__.split("\n")[0], identity_check_v2="passed", fits={})
for (tset, sel, comp), Sx in R.groupby(["test_set", "selection", "compliance"], sort=False):
    x, g, s = Sx.logT_pre.values, Sx.G.values, Sx.seG.values
    f = lambda lts: np.sum(((g - 3 * np.log10(1 + 10 ** ((lts - x) / 3))) / s) ** 2)
    o = minimize_scalar(f, bounds=(-14, -3), method="bounded"); lr = stats.linregress(x, g)
    grid = np.linspace(o.x - 3, o.x + 3, 6001); c2 = np.array([f(v) for v in grid]); scale = max(1.0, o.fun / (len(x) - 1))
    ci = grid[c2 <= o.fun + 3.84 * scale]
    out["fits"][f"{tset}/{sel}/{comp}"] = dict(intervals=list(Sx.interval), logT_pre=[round(float(v), 3) for v in x], G=[round(float(v), 3) for v in g],
        seG=[round(float(v), 3) for v in s], logTstar=float(o.x), logTstar_ci95=[float(ci.min()), float(ci.max())], chi2=float(o.fun), dof=len(x) - 1,
        db_um={k: [float((12 * m * 10 ** v / RG) ** (1 / 3) * 1e6) for v in (o.x, ci.min(), ci.max())] for k, m in MU.items()},
        ols_slope=float(lr.slope), ols_se=float(lr.stderr), ols_p=float(lr.pvalue), R2=float(lr.rvalue ** 2))
OJ.write_text(json.dumps(out, indent=1), encoding="utf-8")
pd.set_option("display.width", 230)
show = R[(R.selection == "rule") & (R.interval.isin(["inj1p1", "inj1p2"]))]
print(show[["test_set", "compliance", "interval", "logT_post", "se_post", "n_post", "G", "seG", "tests_post", "flag"]].round(3).to_string())
for k, v in out["fits"].items():
    if "/rule/" in k: print(k, "db(mu1.2)", [round(z, 1) for z in v["db_um"]["mu1.2e-3"]], "chi2", round(v["chi2"], 2), "slope", round(v["ols_slope"], 3), "+-", round(v["ols_se"], 3))
