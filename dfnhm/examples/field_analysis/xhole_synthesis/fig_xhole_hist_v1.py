"""Histograms of pre vs post cross-hole fitted parameters (16 Dec 2026, DESCRIPTIVE). 23 usable pairs (quality A/B in both campaigns) of
data/cri_paired_D_v12.csv (Theis fits on common windows: T, S, D = T/S); t_c from data/cri_paired_D.csv for the same pairs.
Paired Wilcoxon (two-sided) and median paired change shown. usage: python3 .../fig_xhole_hist_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd, matplotlib, matplotlib.ticker; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import wilcoxon
from matplotlib.patches import Patch
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]; DA = os.path.join(EX, "..", "..", "data")
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CPRE, CPOST = "#2166ac", "#b2182b"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
V = pd.read_csv(f"{DA}/cri_paired_D_v12.csv"); V = V[V.usable]; C = pd.read_csv(f"{DA}/cri_paired_D.csv")[["source", "obs", "tc_pre", "tc_post"]]
V = V.merge(C, on=["source", "obs"], how="left")
P = [("T0", "T1", "log T (m²/s)", "a. Transmissivity"), ("S0", "S1", "log S (–)", "b. Storativity"), ("D0", "D1", "log D (m²/s)", "c. Diffusivity"), ("tc_pre", "tc_post", "log t$_c$ (s)", "d. Characteristic time")]
fig, axs = plt.subplots(2, 2, figsize=(150/25.4, 110/25.4)); fig.subplots_adjust(left=0.09, right=0.98, top=0.92, bottom=0.17, hspace=0.55, wspace=0.25)
for ax, (a, b, xl, ttl) in zip(axs.flat, P):
    x0, x1 = np.log10(V[a].values), np.log10(V[b].values); m = np.isfinite(x0) & np.isfinite(x1); x0, x1 = x0[m], x1[m]
    lo, hi = np.floor(min(x0.min(), x1.min()) * 4) / 4, np.ceil(max(x0.max(), x1.max()) * 4) / 4; bins = np.arange(lo, hi + 0.25, 0.25)
    ax.hist(x0, bins=bins, color=CPRE, alpha=0.45, edgecolor="white", lw=0.5); ax.hist(x1, bins=bins, color=CPOST, alpha=0.45, edgecolor="white", lw=0.5)
    ax.hist(x0, bins=bins, histtype="step", color=CPRE, lw=1.0); ax.hist(x1, bins=bins, histtype="step", color=CPOST, lw=1.0)
    for v, c in ((np.median(x0), CPRE), (np.median(x1), CPOST)): ax.axvline(v, c=c, lw=1.0, ls=(0, (3, 2)))
    d = x1 - x0; p = wilcoxon(d).pvalue; ax.set_ylim(0, ax.get_ylim()[1] * 1.55); ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.5))
    ax.text(0.98, 0.97, f"median Δ = {np.median(d):+.2f} (×{10 ** np.median(d):.2g})\nup {int((d > 0).sum())}/{len(d)}, Wilcoxon p = {p:.2g}", transform=ax.transAxes, ha="right", va="top", fontsize=6, color=INK, bbox=dict(fc="white", ec="none", alpha=0.9, pad=0.4), zorder=10)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.set_xlabel(xl); ax.set_ylabel("pairs"); ax.set_title(ttl, loc="left", fontsize=7, fontweight="bold", color=INK)
fig.legend(handles=[Patch(fc=CPRE, alpha=0.45, ec=CPRE, label="before (Jan 2017)"), Patch(fc=CPOST, alpha=0.45, ec=CPOST, label="after (Mar 2017)"),
                    plt.Line2D([], [], c=INK2, ls=(0, (3, 2)), lw=1.0, label="median")], loc="lower center", ncol=3, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, -0.01))
fig.text(0.5, 0.06, f"cross-hole pairs fitted in both campaigns (quality A/B), n = {len(V)}; Theis fits on common windows", ha="center", fontsize=6, color=INK2)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
