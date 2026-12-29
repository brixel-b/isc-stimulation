"""gains_prepost_v2 (29 Dec 2026): pre/post transmissivity gains of the six stimulated intervals, rebuilt after audit pass 2 (MA1).
Inputs: out/pre_pt_v1.csv, out/post_pt_all_v4.csv (same CBP/Neuzil fits as v1), posths_pt_summary.txt (post V and dp).
Changes from v1 (amendment logged in gains_prepost_v2_rules.md before this script was run):
1. Storage from the measured injected volume over the pulse amplitude, rc^2 = (V/dp) rho g / pi. This is what both campaigns' Vs*Ceff
   already equal (Ceff = V/(Vw dp)), so the interval length (Vw) cancels and the INJ1-2 / INJ1-3 length question does not affect T.
   Post INJ1-1 is corrected by -0.017 to -0.025 log (its fit used Vs 0.110 with a Ceff computed from Vw 0.106).
2. Explicit test rule, the same in both campaigns: a test is excluded if its 2x-misfit T range reaches the search edge, if alpha sits
   at the upper bound (storage-dominated), or if less than 20 % of the pulse remains at the first sample (decay not resolved).
   An interval left with no test in a campaign keeps all its tests and is flagged.
3. Two compliance treatments: MEASURED (primary; each test's own V/dp) and FIXED (bracket; every test of the interval, pre and post,
   re-scaled to the geometric mean pre V/dp of that interval, i.e. the gain from the pulse time t0 alone).
4. Sensitivity: the four post tests not in the audited test table (pt_inj1p1_a, pt_inj1p1_o, pt_inj1p3_a, pt_inj1p5_e) left out.
Interval log T = mean over tests; s.e. as v1 (max of scatter s.e. and fit-range s.e.); gain s.e. = hypot(se_pre, se_post).
usage (from the repository root): python3 -I -B dfnhm/examples/field_analysis/pt_raw_check/gains_prepost_v2.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT)]
from paths import OUT, FIELD_DATA
import numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar
OCSV = OUT / "gains_prepost_v2.csv"; OTEST = OUT / "gains_prepost_v2_tests.csv"; OJ = OUT / "gains_prepost_v2.json"
for f in (OCSV, OTEST, OJ): assert not f.exists(), f"{f} exists: outputs are never overwritten"
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
UNMATCHED = {"pt_inj1p1_a", "pt_inj1p1_o", "pt_inj1p3_a", "pt_inj1p5_e"}
PRE = pd.read_csv(OUT / "pre_pt_v1.csv"); POST = pd.read_csv(OUT / "post_pt_all_v4.csv")
S = pd.read_csv(FIELD_DATA / "post_pt_mar2017" / "posths_pt_summary.txt", sep="\t", encoding="utf-8"); S.columns = [c.strip() for c in S.columns]
S = S.set_index("test")
PRE = PRE.assign(campaign="pre", H1=PRE.H_first, VoverDp=PRE.vs * PRE.ceff)
POST = POST.assign(campaign="post", H1=POST.H_at_1s, VoverDp=[S.loc[t, "shut_in_v"] / (S.loc[t, "dp"] * 1e3) for t in POST.test])
cols = ["campaign", "interval", "test", "logT_fit", "logT_lo", "logT_hi", "width", "at_edge", "alpha_at_bound", "log_alpha", "H1", "vs", "ceff", "VoverDp"]
T = pd.concat([PRE[cols], POST[cols]], ignore_index=True)
T["dlog_storage_fix"] = np.log10(T.VoverDp / (T.vs * T.ceff))            # 1: storage from V/dp
for c in ("logT_fit", "logT_lo", "logT_hi"): T[c + "_m"] = T[c] + T.dlog_storage_fix
gref = T[T.campaign == "pre"].groupby("interval").VoverDp.apply(lambda v: float(np.exp(np.mean(np.log(v)))))
T["dlog_to_fixed"] = -np.log10(T.VoverDp / T.interval.map(gref))       # 3: fixed compliance
for c in ("logT_fit", "logT_lo", "logT_hi"): T[c + "_f"] = T[c + "_m"] + T.dlog_to_fixed
T["excl_edge"] = T.at_edge; T["excl_alpha_upper"] = T.alpha_at_bound & (T.log_alpha > 0); T["excl_unresolved"] = T.H1 < 0.2
T["excluded"] = T.excl_edge | T.excl_alpha_upper | T.excl_unresolved; T["unmatched"] = T.test.isin(UNMATCHED)
T.to_csv(OTEST, index=False, encoding="utf-8")

def camp(df, s):
    x = df["logT_fit" + s]; n = len(df); hw = (df["logT_hi" + s] - df["logT_lo" + s]) / 2
    sd = x.std(ddof=1) if n > 1 else np.nan
    return float(x.mean()), float(np.nanmax([sd / np.sqrt(n) if n > 1 else 0, np.sqrt(np.mean(hw ** 2)) / np.sqrt(n)])), n

rows = []
for sel in ("rule", "rule_no_unmatched", "all"):
    for comp, s in (("measured", "_m"), ("fixed", "_f")):
        for iv in IV:
            r = dict(selection=sel, compliance=comp, interval=iv); flag = []
            for cp in ("pre", "post"):
                d = T[(T.interval == iv) & (T.campaign == cp)]
                if sel != "all":
                    k = d[~d.excluded & ~(d.unmatched if sel == "rule_no_unmatched" else False)]
                    if len(k): d = k
                    else: flag.append(f"{cp}: no test passes, all kept")
                m, se, n = camp(d, s); r.update({f"logT_{cp}": m, f"se_{cp}": se, f"n_{cp}": n, f"tests_{cp}": " ".join(d.test)})
            r.update(G=r["logT_post"] - r["logT_pre"], seG=float(np.hypot(r["se_pre"], r["se_post"])), flag="; ".join(flag)); rows.append(r)
R = pd.DataFrame(rows); R.to_csv(OCSV, index=False, encoding="utf-8")

RG, MU = 1000 * 9.81, 1e-3
out = dict(note=__doc__.split("\n")[0], storage_reference_pre_VoverDp=gref.to_dict(), fits={})
for (sel, comp), Sx in R.groupby(["selection", "compliance"], sort=False):
    x, g, s = Sx.logT_pre.values, Sx.G.values, Sx.seG.values
    f = lambda lts: np.sum(((g - 3 * np.log10(1 + 10 ** ((lts - x) / 3))) / s) ** 2)
    o = minimize_scalar(f, bounds=(-14, -3), method="bounded"); lr = stats.linregress(x, g)
    out["fits"][f"{sel}/{comp}"] = dict(intervals=list(Sx.interval), logT_pre=[round(float(v), 3) for v in x], G=[round(float(v), 3) for v in g],
        seG=[round(float(v), 3) for v in s], const_aperture_logTstar=float(o.x), const_aperture_db_um=float((12 * MU * 10 ** o.x / RG) ** (1 / 3) * 1e6),
        const_aperture_chi2=float(o.fun), dof=len(x) - 1, ols_slope=float(lr.slope), ols_se=float(lr.stderr), ols_p=float(lr.pvalue), R2=float(lr.rvalue ** 2))
excl = T[T.excluded]; out["excluded_tests"] = {t: [k for k in ("excl_edge", "excl_alpha_upper", "excl_unresolved") if bool(rw[k])] for t, rw in excl.set_index("test").iterrows()}
OJ.write_text(json.dumps(out, indent=1), encoding="utf-8")
pd.set_option("display.width", 220)
print(R[["selection", "compliance", "interval", "logT_pre", "se_pre", "n_pre", "logT_post", "se_post", "n_post", "G", "seG", "flag"]].round(3).to_string())
print(json.dumps(out["excluded_tests"], indent=1))
for k, v in out["fits"].items(): print(k, "db", round(v["const_aperture_db_um"], 1), "chi2", round(v["const_aperture_chi2"], 2), "slope", round(v["ols_slope"], 3), "+-", round(v["ols_se"], 3))
