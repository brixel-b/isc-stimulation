"""cpfield (29 Dec 2026): pre-registered in cpfield_prereg.md (commit 75fb0f80, written before this script). Field tests of critical-path
predictions: F1 weakly connected pairs gain most; F2 local (pulse-test) and inter-well (cross-hole) gains decouple.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B cpfield.py -> out/cpfield/f1_units.csv, f2_units.csv, summary.json"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OD = os.path.join(EX, "out", "cpfield"); os.makedirs(OD, exist_ok=True); FS = os.path.join(OD, "summary.json"); assert not os.path.exists(FS)
rng = np.random.default_rng(20261229); NP = 5000
ON = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); CS = pd.read_csv(os.path.join(ROOT, "audit", "inputs_amend1", "cs_a1_quick.csv"))
PR = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv")).set_index("interval").dlogT_refit
R = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "interval_distances.csv"), index_col=0)
dist = lambda s, o: float(R.loc[s, o]) if s in R.index and o in R.columns else np.nan


def perm(x, y, g, sign):
    x, y, g = np.asarray(x, float), np.asarray(y, float), np.asarray(g); rho = float(spearmanr(x, y)[0]); idx = [np.flatnonzero(g == k) for k in np.unique(g)]; null = np.empty(NP)
    for i in range(NP):
        yp = y.copy()
        for k in idx: yp[k] = y[rng.permutation(k)]
        null[i] = spearmanr(x, yp)[0]
    p = float((1 + np.sum(sign * null >= sign * rho)) / (NP + 1)); return rho, p


def f1_verdict(n, rho, p, sign):
    if n < 15: return "UNDERPOWERED"
    return "SUPPORTED" if sign * rho >= 0.3 and p < 0.05 else "NOT SUPPORTED"


def f2_verdict(n, rho, p):
    if n < 15: return "UNDERPOWERED"
    return "DECOUPLED" if abs(rho) < 0.3 else ("COUPLED" if rho >= 0.5 and p < 0.05 else "INCONCLUSIVE")


B = ON[(ON.fld3 == "both") & np.isfinite(ON.dlog_ton)].copy()
B["r"] = [dist(s, o) for s, o in zip(B.source, B.obs)]; B["Wt"] = np.log10(B.ton_pre / B.r ** 2)
B["a_pre"] = np.log10(B.A_pre / B.Qpre); B["a_post"] = np.log10(B.A_post / B.Qpost); B["da"] = B.a_post - B.a_pre
B["L"] = [np.nanmean([PR.get(s, np.nan), PR.get(o, np.nan)]) if np.isfinite(PR.get(s, np.nan)) and np.isfinite(PR.get(o, np.nan)) else np.nan for s, o in zip(B.source, B.obs)]
B["L_obs"] = [PR.get(o, np.nan) for o in B.obs]; B.to_csv(os.path.join(OD, "f1_units.csv"), index=False, encoding="utf-8")
S = {}
b1 = B.dropna(subset=["Wt", "da"]); r1, p1 = perm(b1.Wt, b1.da, b1.source, +1)
S["F1_primary"] = dict(n=int(len(b1)), n_sources=int(b1.source.nunique()), rho=r1, p=p1, verdict=f1_verdict(len(b1), r1, p1, +1), predicted="rho > 0")
b2 = B.dropna(subset=["a_pre", "dlog_ton"]); r2, p2 = perm(b2.a_pre, b2.dlog_ton, b2.source, -1)
S["F1_secondary"] = dict(n=int(len(b2)), rho=r2, p=p2, verdict=f1_verdict(len(b2), r2, p2, -1), predicted="rho < 0")
C = CS[CS.determinable == True].copy()
C = C.merge(B[["source", "obs", "Wt"]], on=["source", "obs"], how="left")
C["L"] = [np.nanmean([PR.get(s, np.nan), PR.get(o, np.nan)]) if np.isfinite(PR.get(s, np.nan)) and np.isfinite(PR.get(o, np.nan)) else np.nan for s, o in zip(C.source, C.obs)]
C["L_obs"] = [PR.get(o, np.nan) for o in C.obs]; C.to_csv(os.path.join(OD, "f2_units.csv"), index=False, encoding="utf-8")
cw = C.dropna(subset=["Wt"])
S["F1_desc_CS"] = dict(n=int(len(cw)), rho_Wt_dlogT=float(spearmanr(cw.Wt, cw.dlogT)[0]) if len(cw) > 2 else None, rho_Wt_dlogD=float(spearmanr(cw.Wt, cw.dlogD)[0]) if len(cw) > 2 else None)
c2 = C.dropna(subset=["L", "dlogT"]); r3, p3 = perm(c2.L, c2.dlogT, c2.source, +1)
S["F2_primary"] = dict(n=int(len(c2)), n_sources=int(c2.source.nunique()), rho=r3, p_coupled=p3, verdict=f2_verdict(len(c2), r3, p3),
                       rho_obs_only=float(spearmanr(c2.L_obs, c2.dlogT)[0]))
b3 = B.dropna(subset=["L", "dlog_ton"]); r4, p4 = perm(b3.L, b3.dlog_ton, b3.source, +1)
S["F2_secondary"] = dict(n=int(len(b3)), rho=r4, p_coupled=p4, verdict=f2_verdict(len(b3), r4, p4), rho_obs_only=float(spearmanr(b3.L_obs, b3.dlog_ton)[0]))
json.dump(S, open(FS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
