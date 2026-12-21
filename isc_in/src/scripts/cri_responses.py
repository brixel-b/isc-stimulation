"""Pre-stimulation constant-rate (CRI) tests: detect cross-hole responses, fit Theis
s = A*E1(tc/t)  ->  tc = r^2 S/(4T)  (characteristic time, independent of Q and r)."""
import sys, glob, os, numpy as np, pandas as pd
from scipy.special import exp1
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
root = sys.argv[1]; out = sys.argv[2]
rows, curves = [], {}
for d in sorted(os.listdir(root)):
    fs = sorted(f for f in glob.glob(f"{root}/{d}/*_bu.txt"))
    tags = sorted({os.path.basename(f).replace("cri_", "").replace("_inj", "").replace("_mon", "").replace("_bu.txt", "") for f in fs})
    for tag in tags:                                   # e.g. inj1p5 and inj1p5_2
        parts = [pd.read_csv(f, sep="\t") for f in fs if os.path.basename(f).replace("cri_","").replace("_inj","").replace("_mon","").replace("_bu.txt","") == tag]
        for x in parts:
            t = x.e_time.values.astype(float)
            for c in x.columns[1:]:
                p = x[c].values.astype(float); src = c.replace("_", "") == d
                BASE = p[0] if src else np.nanmedian(p[t <= 10]); ok = np.isfinite(p) & (t > 0); tt, pp = t[ok], p[ok]
                noise = np.nanstd(np.diff(pp)) / np.sqrt(2)
                sm = median_filter(pp, size=min(61, len(pp)//5*2+1))
                # log-spaced samples of smoothed curve
                idx = np.unique(np.geomspace(1, len(tt) - 1, 120).astype(int))
                ts, ps = tt[idx], sm[idx]
                early = BASE
                dp_end = np.median(sm[-max(5, len(sm)//50):]) - early
                trend = pd.Series(ps).corr(pd.Series(np.log(ts)), method="spearman")
                resp = (not src) and dp_end > max(4 * noise, 1.0) and trend > 0.6
                r = dict(test=tag, source=d, obs=c.replace("_", ""), is_source=src, duration_s=tt[-1],
                         noise_kPa=noise, dp_end_kPa=dp_end, dp_max_kPa=np.nanmax(sm) - early,
                         ratio_to_source=np.nan, trend=trend, response=resp, tc_s=np.nan, A_kPa=np.nan, fit_rms=np.nan)
                if resp:
                    y = ps - early
                    f = lambda q: (10**q[0]) * exp1(10**q[1] / ts) - y
                    best = None
                    for g in np.linspace(0, np.log10(ts[-1]) + 1, 8):
                        s = least_squares(f, [np.log10(max(dp_end, .1)) - .5, g], bounds=([-3, -2], [4, 8]))
                        if best is None or s.cost < best.cost: best = s
                    r.update(A_kPa=10**best.x[0], tc_s=10**best.x[1], fit_rms=np.sqrt(np.mean(best.fun**2)))
                    curves[(tag, r["obs"])] = (ts, y, best.x)
                rows.append(r)
o = pd.DataFrame(rows)
src = o[o.is_source].set_index("test").dp_end_kPa
o["ratio_to_source"] = o.dp_end_kPa / o.test.map(src)
o.to_csv(out, index=False)
np.save(out.replace(".csv", "_curves.npy"), curves, allow_pickle=True)
pd.set_option("display.width", 220)
print(o[o.is_source][["test", "duration_s", "dp_end_kPa"]].round(1).to_string(index=False))
print()
m = o[~o.is_source].pivot_table(index="obs", columns="test", values="response", aggfunc="first")
print(m.replace({True: "X", False: "."}).to_string())
print("\nresponses:", int(o.response.sum()), "of", int((~o.is_source).sum()))
