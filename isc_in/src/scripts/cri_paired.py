"""Pair pre/post constant-rate tests per source; truncate each pair to a common time window;
detect responses and fit Theis s = A E1(tc/t) in that window.  D/D0 = tc_pre/tc_post (same r)."""
import sys, glob, os, numpy as np, pandas as pd
from scipy.special import exp1
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
PRE, POST, OUT = sys.argv[1:4]; FIXED = float(sys.argv[4]) if len(sys.argv) > 4 else None

def tests(root):
    out = {}
    for f in glob.glob(f"{root}/*/*_bu.txt"):
        b = os.path.basename(f).replace("cri_", "").replace("_bu.txt", "")
        src = b.split("_")[0]; tag = b.replace("_inj", "").replace("_mon", "")
        if src.startswith("sbh"): continue
        out.setdefault(tag, {"src": src, "files": []})["files"].append(f)
    return out

def load(files):
    cols = {}
    for f in files:
        x = pd.read_csv(f, sep="\t"); t = x.e_time.values.astype(float)
        for c in x.columns[1:]: cols[c.replace("_", "")] = (t, x[c].values.astype(float))
    return cols

def analyse(cols, src, tmax):
    rows = {}
    for obs, (t, p) in cols.items():
        BASE = p[0] if obs == src else np.nanmedian(p[t <= 10]); ok = np.isfinite(p) & (t > 0) & (t <= tmax); tt, pp = t[ok], p[ok]
        if len(tt) < 30: continue
        noise = np.nanstd(np.diff(pp)) / np.sqrt(2)
        sm = median_filter(pp, size=min(61, len(pp)//5*2+1))
        sm = sm - BASE
        idx = np.unique(np.geomspace(1, len(tt)-1, 120).astype(int)); ts, ys = tt[idx], sm[idx]
        dp = np.median(sm[-max(5, len(sm)//50):])
        trend = pd.Series(ys).corr(pd.Series(np.log(ts)), method="spearman")
        r = dict(obs=obs, dp=dp, noise=noise, trend=trend, resp=(obs != src) and dp > max(4*noise, 1.0) and trend > 0.6, A=np.nan, tc=np.nan, rms=np.nan)
        if obs == src: r["src_dp"] = dp
        if r["resp"]:
            f = lambda q: 10**q[0]*exp1(10**q[1]/ts) - ys; best = None
            for g in np.linspace(0, np.log10(ts[-1])+1, 8):
                s = least_squares(f, [np.log10(max(dp, .1))-.5, g], bounds=([-3, -2], [4, 8]))
                if best is None or s.cost < best.cost: best = s
            r.update(A=10**best.x[0], tc=10**best.x[1], rms=np.sqrt(np.mean(best.fun**2)), tc_over_window=10**best.x[1]/tmax)
        rows[obs] = r
    return rows

pre, post = tests(PRE), tests(POST)
recs = []
for ptag, P in sorted(pre.items()):
    cp = load(P["files"]); dpre = max(v[0][-1] for v in cp.values())
    for qtag, Q in sorted(post.items()):
        if Q["src"] != P["src"]: continue
        cq = load(Q["files"]); dpost = max(v[0][-1] for v in cq.values())
        win = FIXED if FIXED else min(dpre, dpost)
        if win > min(dpre, dpost): continue
        a, b = analyse(cp, P["src"], win), analyse(cq, P["src"], win)
        sa, sb = a.get(P["src"], {}).get("dp", np.nan), b.get(P["src"], {}).get("dp", np.nan)
        for obs in sorted(set(a) & set(b)):
            if obs == P["src"]: continue
            recs.append(dict(source=P["src"], pre_test=ptag, post_test=qtag, window_s=win, dur_pre=dpre, dur_post=dpost,
                             src_dp_pre=sa, src_dp_post=sb, obs=obs,
                             resp_pre=a[obs]["resp"], resp_post=b[obs]["resp"], dp_pre=a[obs]["dp"], dp_post=b[obs]["dp"],
                             tc_pre=a[obs]["tc"], tc_post=b[obs]["tc"], A_pre=a[obs]["A"], A_post=b[obs]["A"], rms_pre=a[obs]["rms"], rms_post=b[obs]["rms"]))
o = pd.DataFrame(recs)
o = o[(o.src_dp_pre > 5) & (o.src_dp_post > 5)]                     # drop failed injections
o["D_ratio"] = o.tc_pre / o.tc_post
o["status"] = np.select([o.resp_pre & o.resp_post, ~o.resp_pre & o.resp_post, o.resp_pre & ~o.resp_post], ["both", "new", "lost"], "none")
o.to_csv(OUT, index=False)
print(o.groupby(["pre_test", "post_test"]).agg(win=("window_s", "first"), both=("status", lambda s: (s == "both").sum()),
      new=("status", lambda s: (s == "new").sum()), lost=("status", lambda s: (s == "lost").sum())).to_string())
