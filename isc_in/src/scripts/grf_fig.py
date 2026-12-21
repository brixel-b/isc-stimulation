import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
o = pd.read_csv("data/cri_grf_fits.csv")
cols = {"inj1p1": "#257de0", "inj1p4": "#7fb2ee", "inj2p4": "#f47230"}
labs = {"inj1p1": "from S1.2 (stim.)", "inj1p4": "from S3.1 (stim.)", "inj2p4": "from S3"}
fig, (A, B, C) = plt.subplots(1, 3, figsize=(7.48, 3.2), constrained_layout=True)
def pts(ax, x, y, xe=None, ye=None):
    for src, g in o.groupby("source"):
        mk = "D" if src in ("inj1p1", "inj1p4") else "o"; c = cols.get(src, "#9a9a9a"); i = g.index
        if xe is not None: ax.errorbar(x[i], y[i], xerr=xe[i], yerr=ye[i], fmt="none", ecolor=c, elinewidth=.6, alpha=.5, zorder=2)
        ax.scatter(x[i], y[i], s=32 if mk == "o" else 26, marker=mk, c=c, edgecolor="white", lw=.6, zorder=3, label=labs.get(src))
# a: n pre vs post
A.plot([0.9, 3.6], [0.9, 3.6], c="0.3", lw=.8); A.axhline(2, c="#d0d0d0", lw=.7); A.axvline(2, c="#d0d0d0", lw=.7)
pts(A, o.n_pre, o.n_post, 2*o.se_n_pre, 2*o.se_n_post)
A.set(xlim=(0.9, 3.6), ylim=(0.9, 3.6), xlabel="flow dimension n, pre", ylabel="flow dimension n, post")
A.text(3.5, 1.05, f"mean Δn = {o.dn.mean():+.2f}\n{(o.dn>0).mean()*100:.0f}% of pairs increase", ha="right", va="bottom", fontsize=6.3, color=INK2)

# b: dlogD vs log D0 (GRF diffusivity)
rep = pd.read_csv("data/cri_grf_repeat.csv"); SD = 1.4826*np.median(np.abs(rep.dlogDn - rep.dlogDn.median())); lx, ly = np.log10(o.Dn_pre), o.dlogDn
B.axhspan(-2*SD, 2*SD, color="#9a9a9a", alpha=.25, lw=0); B.axhline(0, c="0.3", lw=.8)
ye = 2*np.sqrt(o.se_logt0_pre**2 + o.se_logt0_post**2 + SD**2); xe = 2*o.se_logt0_pre
pts(B, lx, ly, xe, ye)
xx = np.linspace(lx.min() - 0.3, lx.max() + 0.3, 30); lr = stats.linregress(lx, ly); rng = np.random.default_rng(3); boot = []
for _ in range(4000):
    ii = rng.integers(0, len(lx), len(lx)); bb = stats.linregress(lx.values[ii], ly.values[ii]); boot.append(bb.intercept + bb.slope*xx)
lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
B.fill_between(xx, lo, hi, color="#257de0", alpha=.15, lw=0); B.plot(xx, lr.intercept + lr.slope*xx, c="#257de0", lw=1.2)
B.text(0.95, 0.95, f"$D/D_0 \\propto D_0^{{{lr.slope:.2f}}}$", transform=B.transAxes, ha="right", va="top", color="#257de0", fontsize=8)
B.scatter([], [], s=32, c="#9a9a9a", edgecolor="white", lw=.6, label="other faults")
B.legend(fontsize=6, loc="lower left", frameon=True, fancybox=False, framealpha=1, edgecolor="0.8", handletextpad=0.3, borderpad=0.35, labelspacing=0.3)
B.set(xlim=(xx[0], xx[-1]), ylim=(-1.85, 1.75), xlabel=r"pre-stimulation log $D_0$ (m$^2$/s)", ylabel=r"log($D/D_0$), Barker")
# c: Theis vs Barker dlogD, colored by dn
d = pd.read_csv("data/cri_paired_D.csv").merge(o[["source","obs","dlogDn","dn"]], on=["source","obs"])
C.plot([-1.85, 1.75], [-1.85, 1.75], c="0.3", lw=.8); C.axhline(0, c="#d0d0d0", lw=.7); C.axvline(0, c="#d0d0d0", lw=.7)
sc = C.scatter(np.log10(d.D_ratio), d.dlogDn, c=d.dn, cmap="RdBu_r", vmin=-1.2, vmax=1.2, s=30, edgecolor="0.4", lw=.4, zorder=3)
cb = fig.colorbar(sc, ax=C, shrink=0.55, pad=0.02); cb.set_label("Δn", fontsize=7); cb.ax.tick_params(labelsize=6.5)
C.set(xlim=(-0.8, 1.6), ylim=(-1.85, 1.75), xlabel=r"log($D/D_0$), Theis", ylabel=r"log($D/D_0$), Barker")
for ax, l in zip((A, B, C), "abc"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(True, lw=0.4, color="#e6e6e6"); ax.set_axisbelow(True); ax.set_box_aspect(1.12)
    ax.annotate(l + ".", xy=(0, 1), xycoords="axes fraction", xytext=(-34, 4), textcoords="offset points", fontweight="bold", fontsize=9, va="bottom")
fig.savefig("figS_cri_barker.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig("figS_cri_barker.pdf", bbox_inches="tight", pad_inches=0.03)
print(ly.min(), ly.max(), lx.min(), lx.max())
