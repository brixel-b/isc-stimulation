"""Connectivity indicators for every responding source-receiver curve (pre and post, matched windows):
 Theis apparent storativity S (Meier et al. 1998: low apparent S = well connected) and Barker diffusivity D."""
import sys, glob, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grf import grf_dim
from common_q import Q
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
PRE, POST = sys.argv[1:3]
Dm = pd.read_csv("data/interval_distances.csv", index_col=0)
m = pd.read_csv("data/cri_paired_matched.csv"); m = m.sort_values("window_s").groupby(["source","obs"]).tail(1)
m = m[m.status != "none"]
g0 = pd.read_csv("data/cri_grf_fits.csv").set_index(["source","obs"])
def curve(root, tag, obs, tmax):
    src = tag.split("_")[0]
    for f in glob.glob(f"{root}/{src}/*_bu.txt"):
        if os.path.basename(f).replace("cri_","").replace("_bu.txt","").replace("_inj","").replace("_mon","") != tag: continue
        x = pd.read_csv(f, sep="\t"); c = obs[:4] + "_" + obs[4:]
        if c not in x: continue
        t = x.e_time.values.astype(float); p = x[c].values.astype(float); BASE = np.nanmedian(p[t <= 10]); ok = np.isfinite(p) & (t > 0) & (t <= tmax); t, p = t[ok], p[ok]
        sm = median_filter(p, size=min(61, len(p)//5*2+1)) - BASE
        i = np.unique(np.geomspace(1, len(t)-1, 120).astype(int)); return t[i], sm[i]*0.102
def grf_fit(t, s, rD):
    best = None
    for lt0 in np.linspace(np.log10(t[0]) - 4, np.log10(t[-1]) - 2, 7):
        for n0 in (1.5, 2.0, 2.5, 3.0):
            for la in (np.log10(max(s[-1], 1e-3)) - 1, np.log10(max(s[-1], 1e-3)) - 0.3):
                try: r = least_squares(lambda q: grf_dim((10**q[0], 10**q[1], q[2]), t, rD) - s, [la, lt0, n0], bounds=([-5, -10, 1.0], [3, 6, 3.5]), x_scale="jac")
                except Exception: continue
                if best is None or r.cost < best.cost: best = r
    return 10**best.x[1], best.x[2]
rows = []
for _, r in m.iterrows():
    dist = Dm.loc[r.source, r.obs]; rw = 0.074 if r.obs.startswith("inj") else 0.065
    for ph, root, tag, resp, A, tc in [("pre", PRE, r.pre_test, r.resp_pre, r.A_pre, r.tc_pre), ("post", POST, r.post_test, r.resp_post, r.A_post, r.tc_post)]:
        if not resp: continue
        q = Q.get(tag); T = (q/1e6/60)/(4*np.pi*A*0.102) if q else np.nan; D_th = dist**2/(4*tc)
        if (r.source, r.obs) in g0.index and r.status == "both":
            t0, n = g0.loc[(r.source, r.obs), f"t0_{ph}"], g0.loc[(r.source, r.obs), f"n_{ph}"]
        else:
            t, s = curve(root, tag, r.obs, r.window_s); t0, n = grf_fit(t, s, dist/rw)
        rows.append(dict(source=r.source, obs=r.obs, status=r.status, phase=ph, test=tag, r=dist, T_theis=T, D_theis=D_th, S_theis=T/D_th if q else np.nan,
                         D_barker=rw**2/(2.2458*t0), n_barker=n))
o = pd.DataFrame(rows); o.to_csv("data/connectivity_indicators.csv", index=False)
print(o.groupby(["phase","status"]).size()); print("missing S (rate unknown):", o.S_theis.isna().sum())
