"""dk_samemethod_v2 (29 Dec 2026, DESCRIPTIVE): dk_samemethod_v1 with the six stimulated intervals in the measured-compliance treatment
taken from the gains of record v2 (out/gains_prepost_v2.csv, rule selection, measured compliance: storage from V/dp and the exclusion
rules of gains_prepost_v2_rules.md). Unstimulated intervals, the equal-compliance treatment and the statistics (unstimulated only) unchanged.
dk_samemethod_v1 (28 Dec 2026, DESCRIPTIVE): change per interval for all 15 intervals with pre and post pulse tests, from the
same-method Python fits, in two treatments (Bernard: "both, compare"):
  eq   = equal compliance: dlog = mean log t0_pre - mean log t0_post (compliance cancels; as the pr refit, but mean not median);
  meas = measured compliance: dlog = mean log T_post - mean log T_pre (pre c_obs2/v_w from the overview, post Ceff/Vs from .m;
         tests without a compliance value are left out of this treatment).
se per campaign = max(sd/sqrt(n), rms half-width of the 2x-misfit log t0 range / sqrt(n)); se of the change = quadrature sum.
Inputs: stimulated out/pre_pt_v1.csv, out/post_pt_all_v4.csv; unstimulated out/unstim_pt_pre_v1.csv, out/unstim_pt_post_v1.csv.
Then the dk_conn statistics (analyse() copied verbatim from dk_connectivity/dk_conn_refit.py, which follows the pre-registered
dk_prereg.md) on the unstimulated intervals for both treatments, with Dmin, Dmean, C, nC, C2 from out/dk_connectivity_refit.
This is a DESCRIPTIVE re-run (inputs changed after the pre-registered test; an amendment is needed before it counts as the test).
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/dk_samemethod_v1.py"""
import sys, json, itertools
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT)]
from paths import OUT
import numpy as np, pandas as pd
from scipy.stats import rankdata, t as tdist
OCSV = OUT / "dk_samemethod_v2.csv"; OJ = OUT / "dk_samemethod_v2.json"; assert not OCSV.exists() and not OJ.exists()
STIM = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
A = pd.read_csv(OUT / "pre_pt_v1.csv"); B = pd.read_csv(OUT / "post_pt_all_v4.csv")
for D_ in (A, B): D_["log_t0"] = np.log10(D_.t0_s); D_["hw"] = (D_.logT_hi - D_.logT_lo) / 2; D_["logT_meas"] = D_.logT_fit
C_ = pd.read_csv(OUT / "unstim_pt_pre_v1.csv"); D = pd.read_csv(OUT / "unstim_pt_post_v1.csv")
for D_ in (C_, D): D_["hw"] = (D_.log_t0_hi - D_.log_t0_lo).abs() / 2
PRE = pd.concat([A[["interval", "test", "log_t0", "hw", "logT_meas"]], C_[["interval", "test", "log_t0", "hw", "logT_meas"]]])
POST = pd.concat([B[["interval", "test", "log_t0", "hw", "logT_meas"]], D[["interval", "test", "log_t0", "hw", "logT_meas"]]])
def camp(df, col):
    df = df[np.isfinite(df[col])]; n = len(df)
    if n == 0: return np.nan, np.nan, 0
    sd = df[col].std(ddof=1) if n > 1 else 0.0
    return df[col].mean(), max(sd / np.sqrt(n), np.sqrt(np.mean(df.hw ** 2)) / np.sqrt(n)), n
R0 = json.loads((OUT / "dk_connectivity_refit" / "result.json").read_text(encoding="utf-8")); G = pd.DataFrame(R0["table"]).set_index("interval")
rows = []
for iv in G.index:
    a, b = PRE[PRE.interval == iv], POST[POST.interval == iv]
    t0a, sa, na = camp(a, "log_t0"); t0b, sb, nb = camp(b, "log_t0")
    Ta, sTa, nTa = camp(a, "logT_meas"); Tb, sTb, nTb = camp(b, "logT_meas")
    rows.append(dict(interval=iv, stim=iv in STIM, dlog_eq=t0a - t0b, se_eq=np.hypot(sa, sb), n_pre=na, n_post=nb,
                     dlog_meas=Tb - Ta, se_meas=np.hypot(sTa, sTb), n_pre_meas=nTa, n_post_meas=nTb, dlog_pr_refit=G.loc[iv, "dlogk"],
                     Dmin=G.loc[iv, "Dmin"], Dmean=G.loc[iv, "Dmean"], C=G.loc[iv, "C"], nC=G.loc[iv, "nC"], C2=G.loc[iv, "C2"]))
T = pd.DataFrame(rows).set_index("interval")
GV = pd.read_csv(OUT / "gains_prepost_v2.csv"); GV = GV[(GV.selection == "rule") & (GV.compliance == "measured")].set_index("interval")
for iv in STIM: T.loc[iv, ["dlog_meas", "se_meas", "n_pre_meas", "n_post_meas"]] = [GV.loc[iv, "G"], GV.loc[iv, "seG"], GV.loc[iv, "n_pre"], GV.loc[iv, "n_post"]]
T = T.reset_index(); T.to_csv(OCSV, index=False, encoding="utf-8")
# ---- analyse() verbatim from dk_conn_refit.py
def sp(a, b): ra, rb = rankdata(a), rankdata(b); return float(np.corrcoef(ra, rb)[0, 1])
def exact_p(y, c):
    ry = rankdata(y) - rankdata(y).mean(); rc = rankdata(c); rc = rc - rc.mean(); den = np.sqrt((ry**2).sum()*(rc**2).sum()); obs = float(ry @ rc/den)
    P = np.array(list(itertools.permutations(range(len(c)))), dtype=np.int8); vals = (rc[P] @ ry)/den
    return obs, float(np.mean(vals >= obs - 1e-12)), int(len(P))
def williams(r12, r13, r23, n):
    R = 1 - r12**2 - r13**2 - r23**2 + 2*r12*r13*r23; rb = (r12 + r13)/2
    tw = (r12 - r13)*np.sqrt((n - 1)*(1 + r23)/(2*((n - 1)/(n - 3))*R + rb**2*(1 - r23)**3)); return float(tw), float(tdist.sf(tw, n - 3))
def analyse(T):
    y = T.absdk.values; c = T.C.values; d = -T.Dmin.values; n = len(T)
    rho_c, p1, nperm = exact_p(y, c); rho_d = sp(y, d); delta = rho_c - rho_d
    jk = np.array([sp(np.delete(y, i), np.delete(c, i)) - sp(np.delete(y, i), np.delete(d, i)) for i in range(n)])
    se = float(np.sqrt((n - 1)/n*np.sum((jk - jk.mean())**2))); tq = float(tdist.ppf(0.975, n - 1)); ci = [delta - tq*se, delta + tq*se]
    tw, pw = williams(rho_c, rho_d, sp(c, d), n)
    return dict(n=n, rho_C=rho_c, p_exact=p1, n_permutations=nperm, rho_negD=rho_d, delta=delta, jackknife_se=se, ci95=ci, williams_t=tw, williams_p_one_sided=pw,
                P1="SUPPORTED" if p1 < 0.05 else "NOT SUPPORTED", P2="SUPPORTED" if ci[0] > 0 else "NOT SUPPORTED")
out = {"status": "DESCRIPTIVE re-run on same-method inputs; not the pre-registered test until amended"}
for v in ("eq", "meas"):
    X = T.copy(); X["dlogk"] = X[f"dlog_{v}"]; X["absdk"] = X.dlogk.abs(); U = X[~X.stim].dropna(subset=["dlogk"]).reset_index(drop=True)
    out[v] = dict(primary=analyse(U), S1_signed=dict(rho_C=sp(U.dlogk, U.C), rho_negD=sp(U.dlogk, -U.Dmin)),
                  rho_abs_negD_unstim=sp(U.absdk, -U.Dmin), rho_abs_negD_all=sp(X.absdk, -X.Dmin.where(~X.stim, 0.0)),
                  PRP=dict(rho_C2=sp(U.dropna(subset=["C2"]).absdk, U.dropna(subset=["C2"]).C2), rho_negD=sp(U.dropna(subset=["C2"]).absdk, -U.dropna(subset=["C2"]).Dmin)))
OJ.write_text(json.dumps(out, indent=1), encoding="utf-8")
pd.set_option("display.width", 220); print(T[["interval", "stim", "dlog_pr_refit", "dlog_eq", "se_eq", "dlog_meas", "se_meas", "n_pre", "n_post", "n_pre_meas"]].round(2).to_string())
print(json.dumps({v: {k: out[v]["primary"][k] for k in ("n", "rho_C", "p_exact", "rho_negD", "P1", "P2")} | {"signed_rho_C": out[v]["S1_signed"]["rho_C"]} for v in ("eq", "meas")}, indent=1))
