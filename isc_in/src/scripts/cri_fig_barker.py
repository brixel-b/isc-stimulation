import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
GREY, BLUE = "#9a9a9a", "#257de0"
F = {"inj1p1":1,"inj1p2":1,"inj1p3":3,"inj1p4":3,"inj1p5":1,"inj2p1":1,"inj2p2":1,"inj2p3":3,"inj2p4":3,"inj2p5":3,
     "prp1p1":1,"prp1p2":3,"prp1p3":3,"prp2p1":1,"prp2p2":3,"prp3p1":1,"prp3p2":3}
cols = {"inj1p1": BLUE, "inj1p4": "#7fb2ee", "inj2p4": "#f47230"}
labs = {"inj1p1": "from S1.2 (stim.)", "inj1p4": "from S3.1 (stim.)", "inj2p4": "from S3"}
o = pd.read_csv("data/cri_grf_fits.csv"); rep = pd.read_csv("data/cri_grf_repeat.csv")
mad = lambda v: 1.4826*np.median(np.abs(v - np.median(v)))
SD, SN = mad(rep.dlogDn.values), mad(rep.dn.values)          # robust (MAD) repeat noise; a few repeat fits fail                         # repeat-test noise (1 sigma)
o["cls"] = [f"s{min(F[a],F[b])}–s{max(F[a],F[b])}" for a, b in zip(o.source, o.obs)]
o["stim"] = o.source.isin(["inj1p1", "inj1p4"])
lx, ly = np.log10(o.Dn_pre).values, o.dlogDn.values
ex = 2*o.se_logt0_pre.values; ey = 2*np.sqrt(o.se_logt0_pre**2 + o.se_logt0_post**2 + SD**2).values
fig, (A, B, C) = plt.subplots(1, 3, figsize=(7.48, 3.2), constrained_layout=True)
def mark(src): return "D" if src in ("inj1p1", "inj1p4") else "o"
# a: by fault class
order = ["s1–s1", "s1–s3", "s3–s3"]; rng = np.random.default_rng(1)
A.axhspan(-2*SD, 2*SD, color=GREY, alpha=.25, lw=0); A.axhline(0, c="0.3", lw=.8)
for i, c in enumerate(order):
    g = o[o.cls == c]; x = i + rng.uniform(-.15, .15, len(g))
    for (src, gg), xx in zip(g.groupby("source"), [x[g.source.values == s] for s in g.groupby("source").groups]):
        A.scatter(xx, gg.dlogDn, s=30 if mark(src) == "o" else 24, marker=mark(src), c=BLUE if src in cols and src != "inj2p4" else GREY, edgecolor="white", lw=.6, zorder=3)
    if len(g): A.plot([i-.25, i+.25], [g.dlogDn.mean()]*2, c="k", lw=1.2)
    A.text(i, -1.75, f"n={len(g)}", ha="center", fontsize=6.5, color="0.3")
A.set(ylim=(-1.85, 1.75), xlim=(-.6, 2.6), ylabel=r"log($D/D_0$), Barker")
A.set_xticks(range(3)); A.set_xticklabels(order, fontsize=7.5)
A.scatter([], [], s=24, marker="D", c=BLUE, edgecolor="white", lw=.6, label="stimulated source"); A.scatter([], [], s=30, c=GREY, edgecolor="white", lw=.6, label="other source")
A.fill_between([], [], [], color=GREY, alpha=.25, label="repeat noise ±2σ")
A.legend(fontsize=6, loc="upper right", frameon=True, fancybox=False, framealpha=1, edgecolor="0.8", handletextpad=0.3, borderpad=0.35, labelspacing=0.3)
# b: log(D/D0) vs log D0 -- all pairs together + binned means
B.axhline(0, c="0.3", lw=.8)
B.errorbar(lx, ly, xerr=ex, yerr=ey, fmt="none", ecolor=GREY, elinewidth=.6, alpha=.45, zorder=2)
B.scatter(lx, ly, s=22, c=GREY, edgecolor="white", lw=.6, zorder=3, label="cross-hole pairs (±2σ)")
edges = np.arange(-3.0, 0.51, 0.5); BX, BY, BE, BN = [], [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    k = (lx >= lo) & (lx < hi)
    if k.sum() < 2: continue
    BX.append(lx[k].mean()); BY.append(ly[k].mean()); BE.append(ly[k].std(ddof=1)/np.sqrt(k.sum())); BN.append(int(k.sum()))
BX, BY, BE = map(np.array, (BX, BY, BE))
B.errorbar(BX, BY, yerr=BE, fmt="s", ms=6.5, c=BLUE, mec="white", mew=.8, elinewidth=1.2, capsize=2.5, zorder=5, label="bin mean ± s.e.")
for x_, y_, e_, n_ in zip(BX, BY, BE, BN): B.text(x_, y_ + e_ + 0.05, str(n_), ha="center", va="bottom", fontsize=6, color=BLUE)
xx = np.linspace(-3.1, 1.3, 30); lr_ = stats.linregress(lx, ly); rb_ = np.random.default_rng(7); boot = []
for _ in range(4000):
    ii = rb_.integers(0, len(lx), len(lx)); bb = stats.linregress(lx[ii], ly[ii]); boot.append(bb.intercept + bb.slope*xx)
lo_, hi_ = np.percentile(boot, [2.5, 97.5], axis=0)
B.fill_between(xx, lo_, hi_, color=BLUE, alpha=.15, lw=0, zorder=1, label="fit, 95% CI")
B.plot(xx, lr_.intercept + lr_.slope*xx, c=BLUE, lw=1.0, zorder=1.5)
B.text(0.96, 0.96, f"$D/D_0 \\propto D_0^{{{lr_.slope:.2f}}}$", transform=B.transAxes, ha="right", va="top", color=BLUE, fontsize=8)
B.set(xlim=(-3.1, 1.3), ylim=(-1.85, 1.75), xlabel=r"pre-stimulation log $D_0$ (m$^2$/s)")
B.legend(fontsize=6, loc="lower left", frameon=True, fancybox=False, framealpha=1, edgecolor="0.8", handletextpad=0.3, borderpad=0.35, labelspacing=0.3)
lr = stats.linregress(lx, ly); rb = np.random.default_rng(7)
# c: flow dimension
C.fill_between([0.9, 3.6], [0.9-2*SN, 3.6-2*SN], [0.9+2*SN, 3.6+2*SN], color=GREY, alpha=.25, lw=0)
C.plot([0.9, 3.6], [0.9, 3.6], c="0.3", lw=.8)
for src, g in o.groupby("source"):
    c = cols.get(src, GREY)
    C.errorbar(g.n_pre, g.n_post, xerr=2*g.se_n_pre, yerr=2*g.se_n_post, fmt="none", ecolor=c, elinewidth=.6, alpha=.5, zorder=2)
    C.scatter(g.n_pre, g.n_post, s=30 if mark(src) == "o" else 24, marker=mark(src), c=c, edgecolor="white", lw=.6, zorder=3)
C.text(3.5, 1.02, f"mean Δn = {o.dn.mean():+.2f} (p = {stats.wilcoxon(o.dn).pvalue:.3f})", ha="right", va="bottom", fontsize=6.3, color=INK2)
C.set(xlim=(0.9, 3.6), ylim=(0.9, 3.6), xlabel="flow dimension n, pre", ylabel="flow dimension n, post")
for ax, l in zip((A, B, C), "abc"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(True, lw=0.4, color="#e6e6e6"); ax.set_axisbelow(True); ax.set_box_aspect(1.12)
    ax.annotate(l + ".", xy=(0, 1), xycoords="axes fraction", xytext=(-34, 4), textcoords="offset points", fontweight="bold", fontsize=9, va="bottom")
fig.align_xlabels([A, B, C])
fig.savefig("figS_cri_diffusivity.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig("figS_cri_diffusivity.pdf", bbox_inches="tight", pad_inches=0.03)
bs = [np.polyfit(lx[ii], ly[ii], 1)[0] for ii in (rb.integers(0, len(lx), len(lx)) for _ in range(4000))]
print("noise sd D %.3f n %.3f | slope %.2f CI %.2f..%.2f | bins" % (SD, SN, lr.slope, *np.percentile(bs, [2.5, 97.5])), np.round(BX, 2), np.round(BY, 2), BN)
print(o.groupby("cls").dlogDn.agg(["size", "mean"]).round(2))
