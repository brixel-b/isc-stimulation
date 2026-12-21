"""Fit Barker GRF (Hytool convention) and Theis (n = 2) to every matched pair, pre and post."""
import sys, glob, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grf import grf_dim
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
PRE, POST = sys.argv[1:3]
PAIRS = sys.argv[3] if len(sys.argv) > 3 else "data/cri_paired_D.csv"
OUT = sys.argv[4] if len(sys.argv) > 4 else "data/cri_grf_fits.csv"
from common_q import Q
def curve(root, tag, obs, tmax):
    src = tag.split("_")[0]
    for f in glob.glob(f"{root}/{src}/*_bu.txt"):
        if os.path.basename(f).replace("cri_","").replace("_bu.txt","").replace("_inj","").replace("_mon","") != tag: continue
        x = pd.read_csv(f, sep="\t"); c = obs[:4] + "_" + obs[4:]
        if c not in x: continue
        t = x.e_time.values.astype(float); p = x[c].values.astype(float); BASE = np.nanmedian(p[t <= 10]); ok = np.isfinite(p) & (t > 0) & (t <= tmax); t, p = t[ok], p[ok]
        sm = median_filter(p, size=min(61, len(p)//5*2+1)); sm -= BASE
        i = np.unique(np.geomspace(1, len(t)-1, 120).astype(int)); return t[i], sm[i]*0.102     # head [m], as in Hytool scripts
def fit(t, s, rD, nfree):
    best = None
    for lt0 in np.linspace(np.log10(t[0]) - 4, np.log10(t[-1]) - 2, 7):
        for n0 in ((1.5, 2.0, 2.5, 3.0) if nfree else (2.0,)):
            for la in (np.log10(max(s[-1], 1e-3)) - 1, np.log10(max(s[-1], 1e-3)) - 0.3):
                if nfree:
                    f = lambda q: grf_dim((10**q[0], 10**q[1], q[2]), t, rD) - s; x0, lb, ub = [la, lt0, n0], [-5, -10, 1.0], [3, 6, 3.5]
                else:
                    f = lambda q: grf_dim((10**q[0], 10**q[1], 2.0), t, rD) - s; x0, lb, ub = [la, lt0], [-5, -10], [3, 6]
                try: r = least_squares(f, x0, bounds=(lb, ub), x_scale="jac")
                except Exception: continue
                if np.isfinite(r.cost) and (best is None or r.cost < best.cost): best = r
    k = len(best.x); nobs = len(s); rss = 2*best.cost
    aicc = nobs*np.log(rss/nobs) + 2*k + 2*k*(k+1)/max(nobs-k-1, 1)
    C = np.linalg.pinv(best.jac.T @ best.jac)*rss/max(nobs-k, 1); se = np.sqrt(np.clip(np.diag(C), 0, None))
    return best.x, se, np.sqrt(rss/nobs), aicc
b = pd.read_csv(PAIRS); rows = []
for _, r in b.iterrows():
    rw = 0.074 if r.obs.startswith("inj") else 0.065; rD = r.r/rw
    out = dict(source=r.source, obs=r.obs, pre_test=r.pre_test, post_test=r.post_test, window_s=r.window_s, r=r.r, rw=rw)
    for ph, root, tag in [("pre", PRE, r.pre_test), ("post", POST, r.post_test)]:
        t, s = curve(root, tag, r.obs, r.window_s)
        xg, seg, rmsg, ag = fit(t, s, rD, True); xt, set_, rmst, at = fit(t, s, rD, False)
        a, t0, n = 10**xg[0], 10**xg[1], xg[2]; q = Q.get(tag)
        Tn = np.log(10)*q/1e6/60/(4*np.pi*a) if q else np.nan; Sn = 2.2458394*Tn*t0/rw**2
        out.update({f"n_{ph}": n, f"se_n_{ph}": seg[2], f"a_{ph}": a, f"t0_{ph}": t0, f"se_logt0_{ph}": seg[1], f"se_loga_{ph}": seg[0],
                    f"Tn_{ph}": Tn, f"Sn_{ph}": Sn, f"Dn_{ph}": rw**2/(2.2458*t0), f"rms_grf_{ph}": rmsg, f"rms_ths_{ph}": rmst,
                    f"dAICc_{ph}": at - ag, f"t0_ths_{ph}": 10**xt[1]})
    rows.append(out)
o = pd.DataFrame(rows)
o["dn"] = o.n_post - o.n_pre; o["dlogDn"] = np.log10(o.Dn_post/o.Dn_pre)
o["dlogTn"] = np.log10(o.Tn_post/o.Tn_pre); o["dlogSn"] = o.dlogTn - o.dlogDn
o.to_csv(OUT, index=False)
pd.set_option("display.width", 220)
print("GRF preferred (dAICc>4): pre %d, post %d of %d" % ((o.dAICc_pre > 4).sum(), (o.dAICc_post > 4).sum(), len(o)))
print("median rms (m): Theis pre %.4f post %.4f | GRF pre %.4f post %.4f" % (o.rms_ths_pre.median(), o.rms_ths_post.median(), o.rms_grf_pre.median(), o.rms_grf_post.median()))
print("n: pre median %.2f, post median %.2f; mean dn %+.2f; median se_n %.2f" % (o.n_pre.median(), o.n_post.median(), o.dn.mean(), pd.concat([o.se_n_pre, o.se_n_post]).median()))
print(o.groupby("source")[["n_pre","n_post","dn","dlogDn","dlogTn","dlogSn"]].mean().round(2).assign(N=o.groupby("source").size()))
