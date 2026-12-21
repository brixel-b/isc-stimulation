import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
GREY, BLUE = "#9a9a9a", "#257de0"
c = np.load("data/source_interval_curves.npy", allow_pickle=True).item()
q = pd.read_csv("data/source_interval_deriv_n.csv").set_index("source")
P = [("inj1p1", "S1.2 (inj1p1)"), ("inj1p2", "S1.1 (inj1p2)"), ("inj1p5", "S1.0 (inj1p5)"), ("inj1p4", "S3.1 (inj1p4)")]
fig, axs = plt.subplots(1, 4, figsize=(9.6, 3.3), layout="constrained")
for ax, (src, name), lab in zip(axs, P, "abcd"):
    for ph, col in [("pre", GREY), ("post", BLUE)]:
        t, s, d, x = c[(src, ph)]; s, d = s/0.102, d/0.102; k = (t >= 1) & (s > 0)
        ax.loglog(t[k], s[k], c=col, lw=1.5)
        kd = (t >= 3) & (d > 0); ax.loglog(t[kd], d[kd], c=col, lw=1.0, ls=(0, (2, 1.5)))
    w = q.loc[src, "window_s"]
    if ax is axs[0]:                                  # derivative guide slopes, shown once
        for slope, nn in [(0.5, 1), (0.0, 2), (-0.5, 3)]:
            xs = np.array([2, 20]); y0 = 300; ax.loglog(xs, y0*(xs/xs[0])**slope, c="0.35", lw=.7)
            ax.text(xs[1]*1.15, y0*(xs[1]/xs[0])**slope, f"n={nn}", fontsize=5.8, color="0.35", va="center")
    ax.axvspan(w/100, w/3, color="#f2f2f2", zorder=0, lw=0)
    ax.set(xlim=(1, w*1.3), ylim=(1, 1000), xlabel="time (s)", title=name)
    ax.title.set_fontsize(8)
    ax.text(0.96, 0.04, f"n (mid): {q.loc[src,'n_mid_pre']:.1f} → {q.loc[src,'n_mid_post']:.1f}", transform=ax.transAxes, va="bottom", ha="right", fontsize=6.5, color=INK, bbox=dict(fc="white", ec="none", pad=1.2), zorder=6)
    if ax is axs[0]: ax.set_ylabel(r"$\Delta p$ and derivative (kPa)")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.grid(True, lw=0.4, color="#e6e6e6", which="major"); ax.set_axisbelow(True); ax.set_box_aspect(1.12)
    ax.annotate(lab + ".", xy=(0, 1), xycoords="axes fraction", xytext=(-30, 4), textcoords="offset points", fontweight="bold", fontsize=9, va="bottom")
h = [plt.Line2D([], [], c=GREY, lw=1.5), plt.Line2D([], [], c=BLUE, lw=1.5), plt.Line2D([], [], c="0.3", lw=1.5), plt.Line2D([], [], c="0.3", lw=1, ls=(0, (2, 1.5)))]
fig.legend(h, ["pre-stimulation", "post-stimulation", "pressure change", "log-derivative (guide slopes: n = 1, 2, 3)"], fontsize=6.5, loc="outside lower center", ncol=4,
           frameon=True, fancybox=False, framealpha=1, edgecolor="0.8", handletextpad=0.4, borderpad=0.35, columnspacing=1.5)
fig.savefig("figS_source_diagnostics.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig("figS_source_diagnostics.pdf", bbox_inches="tight", pad_inches=0.03)
