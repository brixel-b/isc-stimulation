import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
GREY, BLUE = "#9a9a9a", "#257de0"
import sys
MODEL = sys.argv[1] if len(sys.argv) > 1 else "barker"
if MODEL == "theis":
    d = pd.read_csv("data/cri_paired_D.csv"); d = d[np.isfinite(np.log10(d.D0)) & np.isfinite(np.log10(d.D1))]; l0, l1 = np.log10(d.D0), np.log10(d.D1)
else:
    d = pd.read_csv("data/cri_grf_fits.csv"); l0, l1 = np.log10(d.Dn_pre), np.log10(d.Dn_post)
SUF = "_theis" if MODEL == "theis" else ""
bins = np.arange(-3.0, 1.26, 0.25)
fig, ax = plt.subplots(figsize=(2.6, 3.2), constrained_layout=True)
ax.hist(l0, bins=bins, density=True, color=GREY, alpha=.55, edgecolor="white", lw=.6, label="pre-stimulation")
ax.hist(l1, bins=bins, density=True, color=BLUE, alpha=.55, edgecolor="white", lw=.6, label="post-stimulation")
xx = np.linspace(-3.2, 1.4, 300)
for v, c in [(l0, GREY), (l1, BLUE)]:
    ax.plot(xx, stats.gaussian_kde(v)(xx), c=c, lw=1.3)
    ax.axvline(v.mean(), c=c, lw=1, ls="--")
w = stats.wilcoxon(l1 - l0)
ax.text(0.03, 0.83, f"mean log D: {l0.mean():.2f} → {l1.mean():.2f}\nvariance: {l0.var(ddof=1):.2f} → {l1.var(ddof=1):.2f}\n"
        f"n = {len(d)} pairs, Wilcoxon p = {w.pvalue:.1g}", transform=ax.transAxes, ha="left", va="top", fontsize=6.3, color=INK2, bbox=dict(fc="white", ec="none", pad=1.5), zorder=6)
ax.set(xlim=(-3.2, 1.4), ylim=(0, 1.45), xlabel=r"log $D$ (m$^2$/s), " + ("Theis" if MODEL == "theis" else "Barker"), ylabel="probability density")
ax.legend(fontsize=6.3, loc="upper left", frameon=True, framealpha=1, edgecolor="0.8")
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.grid(True, lw=0.4, color="#e6e6e6"); ax.set_axisbelow(True); ax.set_box_aspect(1.12)
fig.savefig(f"figS_cri_D_hist{SUF}.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig(f"figS_cri_D_hist{SUF}.pdf", bbox_inches="tight", pad_inches=0.03)
print(l0.mean(), l1.mean(), l0.var(ddof=1), l1.var(ddof=1), w.pvalue, stats.levene(l0, l1).pvalue)
