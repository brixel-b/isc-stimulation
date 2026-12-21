"""Test 1: does the change in cross-hole connectivity of each source-receiver pair track the seismicity along its path?
Corridor = events within w of the segment joining the two interval midpoints (all six HS stimulations). Relative moment from M0 ~ 10^(1.5 MA)."""
import numpy as np, pandas as pd
from scipy import stats
cat = pd.read_csv("data/seismic_catalogue_viewer.csv").dropna(subset=["MA"]); X = cat[["x", "y", "z"]].values; M0 = 10**(1.5*cat.MA.values)
mid = pd.read_csv("data/interval_midpoints.csv", index_col=0)
o = pd.read_csv("data/connectivity_indicators.csv"); o = o[o.source.str[:4] != o.obs.str[:4]] if False else o
pairs = pd.read_csv("data/cri_paired_D.csv")
def corridor(a, b, w):
    A, B = mid.loc[a, ["x", "y", "z"]].values.astype(float), mid.loc[b, ["x", "y", "z"]].values.astype(float); v = B - A; L2 = v @ v
    s = np.clip((X - A) @ v / L2, 0, 1); d = np.linalg.norm(X - (A + s[:, None]*v), axis=1); m = d < w
    return m.sum(), M0[m].sum(), np.sqrt(L2)
out = []
for w in (1.0, 2.0, 3.0):
    P = pairs.copy(); R = [corridor(r.source, r.obs, w) for r in P.itertuples()]
    P["N"], P["M0"], P["L"] = zip(*R); P["lgN"] = np.log10(1 + P.N); P["lgM"] = np.log10(P.M0 + 1e-8)
    P["dlogD"] = np.log10(P.D1/P.D0); P["dlogT"] = np.log10(P.T1/P.T0); P["dlogS"] = np.log10(P.S1/P.S0); P["lgD0"] = np.log10(P.D0)
    for y in ("dlogD", "dlogT", "dlogS"):
        for xv in ("lgN",):
            Xm = np.c_[np.ones(len(P)), P[["lgD0", xv]].values]; yy = P[y].values; beta, *_ = np.linalg.lstsq(Xm, yy, rcond=None)
            res = yy - Xm @ beta; dof = len(yy) - 3; cov = np.linalg.inv(Xm.T @ Xm)*(res @ res)/dof; tval = beta[2]/np.sqrt(cov[2, 2])
            f = type("F", (), {"params": {xv: beta[2]}, "pvalues": {xv: 2*stats.t.sf(abs(tval), dof)}})
            rs = stats.spearmanr(P[xv], P[y])
            out.append(dict(w=w, y=y, x=xv, n=len(P), frac_with_events=(P.N > 0).mean(), coef=f.params[xv], p=f.pvalues[xv], spearman=rs.statistic, p_sp=rs.pvalue))
    if w == 2.0: P.to_csv("data/pairs_corridor_seismicity_w2m.csv", index=False)
R = pd.DataFrame(out); pd.set_option("display.width", 200); print(R.round(3).to_string(index=False))
# new vs existing links (all links measured after stimulation)
o["pair"] = o.source + "-" + o.obs; st = o.drop_duplicates("pair")[["source", "obs", "status"]]
st = st[st.source.isin(mid.index) & st.obs.isin(mid.index)]
for w in (1.0, 2.0, 3.0):
    st[f"N{w}"] = [corridor(a, b, w)[0] for a, b in zip(st.source, st.obs)]
print(st.groupby("status")[[f"N{w}" for w in (1.0, 2.0, 3.0)]].agg(["median", lambda s: (s > 0).mean(), "size"]).round(2))
for w in (1.0, 2.0, 3.0):
    a, b = st[st.status == "new"][f"N{w}"], st[st.status == "both"][f"N{w}"]; u = stats.mannwhitneyu(a, b)
    print(f"w={w}: new vs both, Mann-Whitney p = {u.pvalue:.3f}; share with events {np.mean(a > 0):.2f} vs {np.mean(b > 0):.2f}")
st.to_csv("data/links_corridor_status.csv", index=False)
