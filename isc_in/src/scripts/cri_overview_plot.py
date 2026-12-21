import sys, glob, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import median_filter
from scipy.special import exp1
root, res, out = sys.argv[1:4]
o = pd.read_csv(res); cur = np.load(res.replace(".csv", "_curves.npy"), allow_pickle=True).item()
tests = list(dict.fromkeys(o.test))
fig, axs = plt.subplots(4, 4, figsize=(15, 13)); axs = axs.ravel()
for ax, tag in zip(axs, tests):
    d = tag.split("_")[0]; suf = "_2" if tag.endswith("_2") else ""
    for kind in ["inj", "mon"]:
        x = pd.read_csv(f"{root}/{d}/cri_{d}_{kind}{suf}_bu.txt", sep="\t"); t = x.e_time.values.astype(float)
        for c in x.columns[1:]:
            obs = c.replace("_", ""); 
            if obs == d: continue
            p = x[c].values.astype(float); BASE = p[0] if obs == d else np.nanmedian(p[t <= 10]); sm = median_filter(p, size=min(61, len(p)//5*2+1)); sm -= BASE
            i = np.unique(np.geomspace(1, len(t)-1, 300).astype(int))
            r = o[(o.test == tag) & (o.obs == obs)].iloc[0]
            if r.response:
                l, = ax.plot(t[i], sm[i], lw=1.2); ts, y, q = cur[(tag, obs)]
                ax.plot(ts, 10**q[0]*exp1(10**q[1]/ts), "--", c=l.get_color(), lw=.8)
                ax.text(t[i][-1], sm[i][-1], f" {obs}", fontsize=6, color=l.get_color(), va="center")
            else: ax.plot(t[i], sm[i], c="0.8", lw=.6, zorder=0)
    ax.set_xscale("log"); ax.set_title(f"{tag} (source dp {o[(o.test==tag)&o.is_source].dp_end_kPa.iloc[0]:.0f} kPa)", fontsize=9)
    ax.set_xlim(1, None); ax.set_ylim(-3, None); ax.tick_params(labelsize=7)
for ax in axs[len(tests):]: ax.axis("off")
fig.supxlabel("time since start of injection (s)"); fig.supylabel("pressure change in observation interval (kPa)")
fig.tight_layout(); fig.savefig(out, dpi=110)
