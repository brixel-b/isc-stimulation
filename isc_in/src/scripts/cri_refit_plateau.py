import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
"""Re-fit every matched pair two ways, to test the T/S split against late-time stabilisation:
 (1) Theis fitted only up to the onset of stabilisation (log-derivative < 40% of its maximum, after the maximum);
 (2) Hantush-Jacob leaky model s = A*W(u, beta), u = tc/t, over the full matched window."""
import sys, glob, os, numpy as np, pandas as pd
from scipy.special import exp1
from scipy.optimize import least_squares
from scipy.ndimage import median_filter, uniform_filter1d
PRE, POST = sys.argv[1:3]
from common_q import Q
Tf = lambda A, q: (q/1e6/60)/(4*np.pi*A*0.102)
# Hantush well function on a log grid
LY = np.linspace(np.log(1e-10), np.log(80), 6000); Y = np.exp(LY)
def W(u, beta):
    f = np.exp(-Y - beta**2/(4*Y))
    cum = np.concatenate([np.cumsum(((f[1:] + f[:-1])/2*np.diff(LY))[::-1])[::-1], [0.0]])   # int_{y}^{inf}
    return np.interp(np.log(u), LY, cum, left=cum[0], right=0.0)
def curve(root, tag, obs, tmax):
    src = tag.split("_")[0]
    for f in glob.glob(f"{root}/{src}/*_bu.txt"):
        if os.path.basename(f).replace("cri_","").replace("_bu.txt","").replace("_inj","").replace("_mon","") != tag: continue
        x = pd.read_csv(f, sep="\t"); c = obs[:4] + "_" + obs[4:]
        if c not in x: continue
        t = x.e_time.values.astype(float); p = x[c].values.astype(float); BASE = np.nanmedian(p[t <= 10]); ok = np.isfinite(p) & (t > 0) & (t <= tmax); t, p = t[ok], p[ok]
        sm = median_filter(p, size=min(61, len(p)//5*2+1)); sm -= BASE
        i = np.unique(np.geomspace(1, len(t)-1, 160).astype(int)); return t[i], sm[i]
def multistart(fun, x0s, lb, ub):
    best = None
    for x0 in x0s:
        s = least_squares(fun, x0, bounds=(lb, ub))
        if best is None or s.cost < best.cost: best = s
    return best
def fit_curve(t, s):
    # stabilisation onset from smoothed Bourdet derivative
    d = np.gradient(uniform_filter1d(s, 9), np.log(t)); d = uniform_filter1d(d, 9)
    imax = int(np.argmax(d)); after = np.where(d[imax:] < 0.4*d[imax])[0]
    tcut = t[imax + after[0]] if len(after) and t[imax + after[0]] < 0.8*t[-1] else t[-1]
    k = t <= tcut; tt, ss = t[k], s[k]
    g0 = np.linspace(0, np.log10(t[-1]) + 0.5, 7)
    th = multistart(lambda q: 10**q[0]*exp1(10**q[1]/tt) - ss, [[np.log10(max(ss[-1], .1)) - .5, g] for g in g0], [-3, -2], [4, 8])
    ha = multistart(lambda q: 10**q[0]*W(10**q[1]/t, 10**q[2]) - s, [[np.log10(max(s[-1], .1)) - .5, g, b] for g in g0[::2] for b in (-3, -1, -0.3)], [-3, -2, -4], [4, 8, 1])
    return dict(tcut=tcut, plateau=tcut < t[-1], A_th=10**th.x[0], tc_th=10**th.x[1], rms_th=np.sqrt(np.mean(th.fun**2)),
                A_ha=10**ha.x[0], tc_ha=10**ha.x[1], beta=10**ha.x[2], rms_ha=np.sqrt(np.mean(ha.fun**2)))
b = pd.read_csv("data/cri_paired_D.csv"); rows = []
for _, r in b.iterrows():
    out = dict(source=r.source, obs=r.obs, pre_test=r.pre_test, post_test=r.post_test, window_s=r.window_s, r=r.r,
               dlogT_orig=np.log10(r.T1/r.T0) if pd.notna(r.T0) else np.nan, dlogS_orig=np.log10(r.S1/r.S0) if pd.notna(r.T0) else np.nan,
               dlogD_orig=np.log10(r.D_ratio))
    for ph, root, tag in [("pre", PRE, r.pre_test), ("post", POST, r.post_test)]:
        t, s = curve(root, tag, r.obs, r.window_s); f = fit_curve(t, s)
        out.update({f"{k}_{ph}": v for k, v in f.items()})
    for m in ("th", "ha"):
        out[f"dlogD_{m}"] = np.log10(out[f"tc_{m}_pre"]/out[f"tc_{m}_post"])
        q0, q1 = Q.get(r.pre_test), Q.get(r.post_test)
        if q0 and q1:
            dT = np.log10(Tf(out[f"A_{m}_post"], q1)/Tf(out[f"A_{m}_pre"], q0)); out[f"dlogT_{m}"] = dT; out[f"dlogS_{m}"] = dT - out[f"dlogD_{m}"]
    rows.append(out)
o = pd.DataFrame(rows); o.to_csv("data/cri_refit_plateau.csv", index=False)
pd.set_option("display.width", 220)
print("plateau detected (pre/post):", int(o.plateau_pre.sum()), int(o.plateau_post.sum()), "of", len(o))
cols = ["dlogD_orig","dlogD_th","dlogD_ha","dlogT_orig","dlogT_th","dlogT_ha","dlogS_orig","dlogS_th","dlogS_ha"]
print(o[cols].mean().round(2).to_string())
print(o.groupby("source")[cols].mean().round(2).to_string())
print("median rms orig-window Theis vs Hantush (post):", o.rms_th_post.median().round(2), o.rms_ha_post.median().round(2))
print(o[o.source=="inj1p1"][["obs","tcut_pre","tcut_post","beta_pre","beta_post","dlogT_th","dlogS_th","dlogT_ha","dlogS_ha"]].round(2).to_string(index=False))
