import sys, glob, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.special import exp1
from scipy.ndimage import median_filter
PRE, POST = sys.argv[1:3]
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
GREY, BLUE = "#9a9a9a", "#257de0"; G = 0.5772
FAULT = {"inj1p4": "S3.1", "inj2p3": "S3.2", "inj1p3": "S3.2", "inj2p4": "S3"}
b = pd.read_csv("data/cri_paired_D.csv").set_index(["source", "obs"])
def curve(root, tag, obs, tmax):
    src = tag.split("_")[0]
    for f in glob.glob(f"{root}/{src}/*_bu.txt"):
        if os.path.basename(f).replace("cri_","").replace("_bu.txt","").replace("_inj","").replace("_mon","") != tag: continue
        x = pd.read_csv(f, sep="\t"); c = obs[:4] + "_" + obs[4:]
        if c not in x: continue
        t = x.e_time.values.astype(float); p = x[c].values.astype(float); BASE = np.nanmedian(p[t <= 10]); ok = np.isfinite(p) & (t > 0) & (t <= tmax); t, p = t[ok], p[ok]
        sm = median_filter(p, size=min(61, len(p)//5*2+1)); sm -= BASE
        i = np.unique(np.geomspace(1, len(t)-1, 400).astype(int)); return t[i], sm[i]
obs_list = sys.argv[3:] or ["inj1p4", "inj2p3"]
fig, axs = plt.subplots(1, len(obs_list), figsize=(2.55*len(obs_list)+0.3, 3.2), constrained_layout=True)
for ax, obs, lab in zip(np.atleast_1d(axs), obs_list, "abcd"):
    r = b.loc[("inj1p1", obs)]
    for phase, root, tag, col, tc, A in [("pre", PRE, r.pre_test, GREY, r.tc_pre, r.A_pre), ("post", POST, r.post_test, BLUE, r.tc_post, r.A_post)]:
        t, s = curve(root, tag, obs, r.window_s)
        ax.plot(t, s, c=col, lw=1.6, alpha=.9, label=f"{phase}-stimulation data")
        tt = np.geomspace(30, r.window_s, 300)
        ax.plot(tt, A*exp1(tc/tt), c=col, lw=.9, ls="--", zorder=4)
        tj = np.geomspace(tc*2, r.window_s*2, 50)                    # Jacob asymptote: s = A [ln(t/tc) - gamma]
        ax.plot(tj, A*(np.log(tj/tc) - G), c=col, lw=.8, ls=":", zorder=4)
        t0 = tc*np.exp(G)                                            # Jacob intercept (s = 0)
        ax.plot([t0], [0], marker="v", ms=5, c=col, zorder=5)
        ax.annotate(f"t$_0$ = {t0:,.0f} s", xy=(t0, 0), xytext=(t0*(1.0 if phase == "pre" else 0.75), -1.45 if phase == "pre" else -0.75), ha="center", fontsize=6.3, color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=.6))
    dT = np.log10(r.T1/r.T0); dS = np.log10(r.S1/r.S0)
    ratio = f"obs./source Δp: {r.dp_pre/r.src_dp_pre:.3f} → {r.dp_post/r.src_dp_post:.2f}"
    ax.text(0.04, 0.96, f"S1.2 (inj1p1) → {FAULT.get(obs, '')} ({obs}), r = {r.r:.1f} m\nΔlog T = {dT:+.2f}   Δlog S = {dS:+.2f}\n{ratio}",
            transform=ax.transAxes, va="top", fontsize=6.3, color=INK)
    ax.set(xscale="log", xlim=(30, r.window_s*1.3), ylim=(-1.8, 15.5), xlabel="time since start of injection (s)")
    if ax is np.atleast_1d(axs)[0]: ax.set_ylabel("observation-interval Δp (kPa)")
    ax.axhline(0, c="0.3", lw=.6)
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    ax.grid(True, lw=0.4, color="#e6e6e6"); ax.set_axisbelow(True); ax.set_box_aspect(1.12)
    ax.annotate(lab + ".", xy=(0, 1), xycoords="axes fraction", xytext=(-34, 4), textcoords="offset points", fontweight="bold", fontsize=9, va="bottom")
h = [plt.Line2D([], [], c=GREY, lw=1.6), plt.Line2D([], [], c=BLUE, lw=1.6), plt.Line2D([], [], c="0.3", lw=.9, ls="--"), plt.Line2D([], [], c="0.3", lw=.8, ls=":")]
np.atleast_1d(axs)[-1].legend(h, ["pre-stimulation", "post-stimulation", "Theis fit", "Jacob line (t$_0$ = 1.78 t$_c$)"], fontsize=6, loc="center left",
                              bbox_to_anchor=(0.0, 0.62), frameon=True, fancybox=False, framealpha=1, edgecolor="0.8")
fig.savefig("figS_cri_semilog_example.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig("figS_cri_semilog_example.pdf", bbox_inches="tight", pad_inches=0.03)
