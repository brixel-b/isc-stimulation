"""RE-RUN ON REFIT DATA (pr_prereg.md, tag pr-prereg-20261216): dlogk replaced by out/pr/intervals.csv dlogT_refit (free alpha, primary);
intervals without a refit change (prp2p1: no usable pre record; inj2p4) dropped. Otherwise identical to dk_conn.py.
Distance vs connectivity test (pre-registration dk_prereg.md v2, tag dkconn-prereg-20261215, approved 15 Dec 22:12). Deterministic.
-> out/dk_connectivity/result.json (never overwritten)"""
import os, json, itertools, numpy as np, pandas as pd
from scipy.stats import rankdata, t as tdist, norm
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); DA = os.path.join(EX, "..", "..", "data")
OUTD = os.path.join(EX, "out", "dk_connectivity_refit"); os.makedirs(OUTD, exist_ok=True); FN = os.path.join(OUTD, "result.json"); assert not os.path.exists(FN)
DK = pd.read_csv(os.path.join(DA, "aperture_all_intervals.csv"), index_col=0); _PR = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0).dlogT_refit; DK["dlogk"] = _PR.reindex(DK.index); DK = DK[DK.dlogk.notna()]; M = pd.read_csv(os.path.join(DA, "interval_midpoints.csv"), index_col=0)
HSI = pd.read_csv(os.path.join(DA, "hs_injection_points.csv")).set_index("hs"); F = pd.read_csv(os.path.join(EX, "out", "fld3", "pairs.csv"))
X = pd.read_csv(os.path.join(DA, "xhole_during_stim.csv"))
STIM = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
def dists(k):
    x = M.loc[k, ["x", "y", "z"]].values.astype(float); r = [np.linalg.norm(x - HSI.loc[h, ["x", "y", "z"]].values.astype(float)) for h in HSI.index]; return min(r), float(np.mean(r))
def conn(k):
    oth = [s for s in STIM if s != k]; s = F[((F.source == k) & F.obs.isin(oth)) | ((F.obs == k) & F.source.isin(oth))]
    d = s[s.pre_3.isin(["RESPONDS", "NO RESPONSE"])]; return (float((d.pre_3 == "RESPONDS").mean()) if len(d) else np.nan), int(len(d))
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
rows = []
for k in DK.index:
    dmin, dmean = dists(k); C, nC = conn(k)
    x2 = X[X.interval == k]; C2 = float((x2.dpmax/x2.dp_inj).max()) if len(x2) else np.nan
    rows.append(dict(interval=k, stim=bool(DK.loc[k, "stimulated"]), dlogk=float(DK.loc[k, "dlogk"]), absdk=abs(float(DK.loc[k, "dlogk"])), Dmin=dmin, Dmean=dmean, C=C, nC=nC, C2=C2))
T = pd.DataFrame(rows); U = T[~T.stim].reset_index(drop=True)
n = len(U); se_z = np.sqrt(1.06/(n - 3)); za = norm.ppf(0.95); power = {str(r): float(norm.sf(za - np.arctanh(r)/se_z)) for r in (0.5, 0.7, 0.9)}
R = dict(prereg_tag="dkconn-prereg-20261215", power=power, underpowered_rule=power["0.7"] < 0.5, table=T.round(4).to_dict(orient="records"), primary=analyse(U))
if R["primary"]["P1"] == "NOT SUPPORTED" and R["underpowered_rule"]: R["primary"]["P1"] = "UNDERPOWERED"
R["S1_signed"] = dict(rho_C=sp(U.dlogk, U.C), rho_negD=sp(U.dlogk, -U.Dmin))
V = U.dropna(subset=["C2"]); R["S2_C2_PRP"] = dict(n=len(V), rho_absdk_C2=sp(V.absdk, V.C2), rho_absdk_negD=sp(V.absdk, -V.Dmin))
R["S3_mean_distance"] = dict(rho_absdk_negDmean=sp(U.absdk, -U.Dmean))
R["S4_leave_one_out_rho_C"] = {U.interval[i]: sp(np.delete(U.absdk.values, i), np.delete(U.C.values, i)) for i in range(n)}
A = T.dropna(subset=["C"]); R["S5_all16"] = dict(n=len(A), rho_absdk_C=sp(A.absdk, A.C), rho_absdk_negD=sp(A.absdk, -A.Dmin))
json.dump(R, open(FN, "x"), indent=1); print(json.dumps({k: R[k] for k in ("power", "primary", "S1_signed", "S2_C2_PRP", "S3_mean_distance", "S5_all16")}, indent=1)); print(U.round(3).to_string())
