"""Within-source (source fixed effects) regression of pair changes on corridor seismicity, controlling log D0 (and distance)."""
import numpy as np, pandas as pd
from scipy import stats
cat0 = pd.read_csv("data/seismic_catalogue_viewer.csv").dropna(subset=["MA"]); mid = pd.read_csv("data/interval_midpoints.csv", index_col=0)
pairs = pd.read_csv("data/cri_paired_D.csv")
def fit(P, y, cols):
    src = pd.get_dummies(P.source, drop_first=True).astype(float).values
    Xm = np.c_[np.ones(len(P)), P[cols].values, src]; yy = P[y].values; b, *_ = np.linalg.lstsq(Xm, yy, rcond=None); r = yy - Xm@b
    dof = len(yy) - Xm.shape[1]; cov = np.linalg.pinv(Xm.T@Xm)*(r@r)/dof; return b[1], 2*stats.t.sf(abs(b[1]/np.sqrt(cov[1, 1])), dof)
rows = []
for label, cat in [("all HS", cat0), ("without HS4", cat0[cat0.hs != "HS4"])]:
    X = cat[["x","y","z"]].values; M0 = 10**(1.5*cat.MA.values)
    for w in (1.0, 2.0, 3.0):
        N, MM = [], []
        for r in pairs.itertuples():
            A, B = mid.loc[r.source, ["x","y","z"]].values.astype(float), mid.loc[r.obs, ["x","y","z"]].values.astype(float); v = B - A
            s = np.clip((X - A)@v/(v@v), 0, 1); m = np.linalg.norm(X - (A + s[:, None]*v), axis=1) < w; N.append(m.sum()); MM.append(M0[m].sum())
        P = pairs.copy(); P["lgN"] = np.log10(1 + np.array(N)); P["lgM"] = np.log10(np.array(MM) + 1e-6); P["lgD0"] = np.log10(P.D0); P["lgr"] = np.log10(P.r)
        for y in ("D", "T", "S"): P["dlog"+y] = np.log10(P[y+"1"]/P[y+"0"])
        for xv in ("lgN", "lgM"):
            d = dict(events=label, w_m=w, measure="log(1+N)" if xv == "lgN" else "log sum M0")
            for y in ("dlogD", "dlogT", "dlogS"):
                c, p = fit(P, y, [xv, "lgD0", "lgr"]); d[f"{y}_coef"] = c; d[f"{y}_p"] = p
            rows.append(d)
R = pd.DataFrame(rows); R.to_csv("data/corridor_within_source.csv", index=False); pd.set_option("display.width", 220); print(R.round(3).to_string(index=False))
