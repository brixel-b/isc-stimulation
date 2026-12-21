"""Single-hole Barker fits to the injection (source) intervals, pre vs post, over the matched window.
Hytool convention with r = rw (rD = 1). Early time (wellbore storage/skin) excluded: t >= TMIN.
Also: flow dimension from the late-time Bourdet derivative slope v (ds/dlnt ~ t^v -> n = 2 - 2v)."""
import sys, glob, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grf import grf_dim
from scipy.optimize import least_squares
from scipy.ndimage import median_filter, uniform_filter1d
PRE, POST = sys.argv[1:3]; TMIN = 60.0
m = pd.read_csv("data/cri_paired_matched.csv")
pairs = m.sort_values("window_s").groupby("source").tail(1)[["source","pre_test","post_test","window_s","src_dp_pre","src_dp_post"]]
pairs = pairs[(pairs.src_dp_pre > 5) & (pairs.src_dp_post > 5)]
def curve(root, tag, col, tmax, npts=200):
    src = tag.split("_")[0]
    for f in glob.glob(f"{root}/{src}/*_bu.txt"):
        if os.path.basename(f).replace("cri_","").replace("_bu.txt","").replace("_inj","").replace("_mon","") != tag: continue
        x = pd.read_csv(f, sep="\t"); c = col[:4] + "_" + col[4:]
        if c not in x: continue
        t = x.e_time.values.astype(float); p = x[c].values.astype(float); BASE = p[0]; ok = np.isfinite(p) & (t > 0) & (t <= tmax); t, p = t[ok], p[ok]
        sm = median_filter(p, size=min(5, len(p)//5*2+1)); sm -= BASE
        i = np.unique(np.geomspace(1, len(t)-1, npts).astype(int)); return t[i], sm[i]*0.102
def deriv(t, s):
    d = np.gradient(uniform_filter1d(s, 7), np.log(t)); return uniform_filter1d(d, 9)
def fit(t, s, rw):
    k = t >= TMIN; t, s = t[k], s[k]; best = None
    for lt0 in np.linspace(-4, 3, 8):
        for n0 in (1.5, 2.0, 2.5, 3.0):
            try: r = least_squares(lambda q: grf_dim((10**q[0], 10**q[1], q[2]), t, 1.0) - s, [np.log10(max(s[-1], 1e-2)) - 1, lt0, n0], bounds=([-5, -10, 1.0], [3, 6, 3.5]), x_scale="jac")
            except Exception: continue
            if best is None or r.cost < best.cost: best = r
    C = np.linalg.pinv(best.jac.T @ best.jac)*2*best.cost/max(len(s)-3, 1)
    return best.x, np.sqrt(np.clip(np.diag(C), 0, None)), np.sqrt(2*best.cost/len(s))
rows, curves = [], {}
for _, p in pairs.iterrows():
    rw = 0.074 if p.source.startswith("inj") else 0.065
    out = dict(source=p.source, pre_test=p.pre_test, post_test=p.post_test, window_s=p.window_s)
    for ph, root, tag in [("pre", PRE, p.pre_test), ("post", POST, p.post_test)]:
        t, s = curve(root, tag, p.source, p.window_s); d = deriv(t, s)
        late = t >= t[-1]/10                                   # last decade
        v = np.polyfit(np.log(t[late]), np.log(np.clip(d[late], 1e-6, None)), 1)[0]
        x, se, rms = fit(t, s, rw)
        out.update({f"n_{ph}": x[2], f"se_n_{ph}": se[2], f"n_deriv_{ph}": 2 - 2*v, f"rms_{ph}": rms, f"s_end_{ph}": s[-1]})
        curves[(p.source, ph)] = (t, s, d, x)
    rows.append(out)
o = pd.DataFrame(rows); o["dn"] = o.n_post - o.n_pre; o["dn_deriv"] = o.n_deriv_post - o.n_deriv_pre
o.to_csv("data/source_interval_grf.csv", index=False)
pd.set_option("display.width", 200); print(o.round(2).to_string(index=False))
np.save("data/source_interval_curves.npy", curves, allow_pickle=True)
