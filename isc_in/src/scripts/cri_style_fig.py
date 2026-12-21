"""Two-panel cross-hole figure styled like figS_cri_diffusivity (no grid):
a. distributions of the characteristic time t_c = r^2/(4D), pre vs post (step histograms + normal fits);
b. log(D/D0) vs log D0: pairs, binned means +/- s.e., linear fit with 95% CI, repeat-noise band.
Usage: python cri_style_fig.py [theis|barker]"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
MODEL = sys.argv[1] if len(sys.argv) > 1 else "theis"
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "legend.edgecolor": "0.8"})
GREY, BLUE = "#9a9a9a", "#257de0"
NOISE = 0.08 if MODEL == "theis" else 0.18          # robust (MAD) repeat-test sd of log D
if MODEL == "theis":
    d = pd.read_csv("data/cri_paired_D.csv"); d = d[(d.tc_pre > 0) & (d.tc_post > 0)]
    t0, t1 = np.log10(d.tc_pre).values, np.log10(d.tc_post).values; D0, D1 = np.log10(d.D0).values, np.log10(d.D1).values
else:
    d = pd.read_csv("data/cri_grf_fits.csv")
    D0, D1 = np.log10(d.Dn_pre).values, np.log10(d.Dn_post).values
    t0, t1 = np.log10(d.r**2/(4*d.Dn_pre)).values, np.log10(d.r**2/(4*d.Dn_post)).values
fig, (a, b) = plt.subplots(1, 2, figsize=(6.4, 2.9), layout="constrained")
# ---- a. characteristic-time distributions ----
lo, hi = np.floor(min(t0.min(), t1.min())*2)/2, np.ceil(max(t0.max(), t1.max())*2)/2
bins = np.arange(lo, hi + 0.01, 0.5); X0, X1 = min(lo - 0.5, 0), max(hi + 0.5, 5); xx = np.linspace(X0, X1, 300)
for v, c, lab in ((t0, GREY, "pre-stimulation"), (t1, BLUE, "post-stimulation")):
    a.hist(v, bins=bins, density=True, histtype="stepfilled", color=c, alpha=.18)
    a.hist(v, bins=bins, density=True, histtype="step", color=c, lw=0.8, alpha=.8)
    mu, sd = stats.norm.fit(v); a.plot(xx, stats.norm.pdf(xx, mu, sd), c=c, lw=1.6, label=lab)
a.text(0.97, 0.97, f"mean log $t_c$: {t0.mean():.2f} → {t1.mean():.2f}\nsd: {t0.std(ddof=1):.2f} → {t1.std(ddof=1):.2f}\nn = {len(t0)} pairs",
       transform=a.transAxes, ha="right", va="top", fontsize=6.3, color=INK2)
a.legend(fontsize=6.3, loc="upper left", frameon=True, framealpha=1, fancybox=False)
ymax = max(stats.norm.pdf(0, 0, t0.std()), stats.norm.pdf(0, 0, t1.std()))
a.set(xlim=(X0, X1), ylim=(0, ymax*1.6), xlabel=r"log $t_c$ (s), " + ("Theis" if MODEL == "theis" else "Barker"), ylabel="probability density")
# ---- b. diffusivity change vs initial diffusivity ----
x, y = D0, D1 - D0
b.axhspan(-2*NOISE, 2*NOISE, color="#e3e3e3", lw=0, zorder=0, label="repeat noise ±2σ")
b.axhline(0, c=INK2, lw=0.8, zorder=1)
b.scatter(x, y, s=14, c=GREY, alpha=.55, lw=0, zorder=2, label="cross-hole pairs")
lr = stats.linregress(x, y); xl = np.linspace(x.min(), x.max(), 100)
n = len(x); se = np.sqrt(np.sum((y - lr.intercept - lr.slope*x)**2)/(n - 2))
ci = stats.t.ppf(0.975, n - 2)*se*np.sqrt(1/n + (xl - x.mean())**2/np.sum((x - x.mean())**2))
b.fill_between(xl, lr.intercept + lr.slope*xl - ci, lr.intercept + lr.slope*xl + ci, color=BLUE, alpha=.15, lw=0, label="fit, 95% CI", zorder=1.5)
b.plot(xl, lr.intercept + lr.slope*xl, c=BLUE, lw=1.4, zorder=3)
edges = np.arange(np.floor(x.min()*2)/2, x.max() + 0.5, 0.5)
for l, h in zip(edges[:-1], edges[1:]):
    k = (x >= l) & (x < h)
    if k.sum() < 2: continue
    m, e = y[k].mean(), y[k].std(ddof=1)/np.sqrt(k.sum())
    b.errorbar(x[k].mean(), m, yerr=e, fmt="s", ms=6, c="k", mec="white", mew=0.6, capsize=2.5, elinewidth=1, zorder=4)
    b.text(x[k].mean(), m - e - 0.06, str(k.sum()), ha="center", va="top", fontsize=6.3, color=INK2, zorder=4)
b.errorbar([], [], yerr=[], fmt="s", ms=6, c="k", capsize=2.5, label="bin mean ± s.e.")
b.text(0.97, 0.60, rf"$D/D_0 \propto D_0^{{{lr.slope:.2f}}}$", transform=b.transAxes, ha="right", fontsize=9, color=BLUE)
b.legend(fontsize=6.3, loc="upper right", frameon=True, framealpha=1, fancybox=False)
b.set(xlabel=r"pre-stimulation log $D_0$ (m$^2$/s)", ylabel=r"log($D/D_0$), " + ("Theis" if MODEL == "theis" else "Barker"))
b.set_ylim(min(-0.6, y.min() - 0.1), max(1.6, y.max() + 0.85))
for ax, lab in ((a, "a."), (b, "b.")):
    if ax is b:
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.text(-0.16, 1.02, lab, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", color=INK)
    ax.set_box_aspect(0.95)
out = f"figS_cri_tc_style_{MODEL}"
fig.savefig(out + ".png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig(out + ".pdf", bbox_inches="tight", pad_inches=0.03)
print(MODEL, "slope %.2f p=%.2g" % (lr.slope, lr.pvalue))
