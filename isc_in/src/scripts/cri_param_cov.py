"""Parameter covariance of the Theis fit s = A E1(tc/t) for the matched pairs: correlation of log A and log tc,
and 1-sigma uncertainty of log T, log D, log S (S = T/D)."""
import sys, glob, os, numpy as np, pandas as pd
from scipy.special import exp1
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
PRE, POST = sys.argv[1:3]
b = pd.read_csv("data/cri_paired_D.csv").dropna(subset=["T0","T1"])
def files(root, tag):
    src = tag.split("_")[0]; suf = tag[len(src):]
    return [f for f in glob.glob(f"{root}/{src}/*_bu.txt") if os.path.basename(f).replace("cri_","").replace("_bu.txt","").replace("_inj","").replace("_mon","") == tag]
def fit(root, tag, obs, tmax):
    for f in files(root, tag):
        x = pd.read_csv(f, sep="\t"); c = obs[:4] + "_" + obs[4:]
        if c not in x: continue
        t = x.e_time.values.astype(float); p = x[c].values.astype(float); BASE = np.nanmedian(p[t <= 10]); ok = np.isfinite(p) & (t > 0) & (t <= tmax); t, p = t[ok], p[ok]
        sm = median_filter(p, size=min(61, len(p)//5*2+1)); sm -= BASE
        i = np.unique(np.geomspace(1, len(t)-1, 120).astype(int)); ts, ys = t[i], sm[i]
        f_ = lambda q: 10**q[0]*exp1(10**q[1]/ts) - ys; best = None
        for g in np.linspace(0, np.log10(ts[-1])+1, 8):
            s = least_squares(f_, [np.log10(max(ys[-1], .1))-.5, g], bounds=([-3,-2],[4,8]))
            if best is None or s.cost < best.cost: best = s
        J = best.jac; dof = max(len(ys)-2, 1); s2 = 2*best.cost/dof
        C = np.linalg.pinv(J.T @ J) * s2
        sa, st = np.sqrt(np.diag(C)); rho = C[0,1]/(sa*st)
        # log T = const - logA ; log D = const - log tc ; log S = log T - log D = const - logA + log tc
        sS = np.sqrt(sa**2 + st**2 - 2*C[0,1])
        return dict(rho=rho, sT=sa, sD=st, sS=sS, tc_over_win=10**best.x[1]/tmax)
rows = []
for _, r in b.iterrows():
    for lab, root, tag in [("pre", PRE, r.pre_test), ("post", POST, r.post_test)]:
        q = fit(root, tag, r.obs, r.window_s)
        if q: rows.append(dict(source=r.source, obs=r.obs, phase=lab, **q))
o = pd.DataFrame(rows); o.to_csv("data/cri_fit_uncertainty.csv", index=False)
pd.set_option("display.width", 200)
print(o.groupby("source")[["rho","sT","sD","sS","tc_over_win"]].median().round(3))
print("all: median rho %.2f, median 1-sigma log T %.3f, log D %.3f, log S %.3f" % tuple(o[["rho","sT","sD","sS"]].median()))
