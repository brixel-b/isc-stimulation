"""Paired box plots of pre vs post cross-hole fitted parameters (16 Dec 2026, DESCRIPTIVE, post hoc tests). Same data as fig_xhole_hist_v1:
23 usable pairs (quality A/B both campaigns) of data/cri_paired_D_v12.csv (Theis, common windows) + t_c from data/cri_paired_D.csv.
Lines join each pair, coloured by source. Tests: paired t (log values), Wilcoxon signed-rank, and a source-cluster bootstrap 95 % CI of the
mean change (5000 draws, seed 20261216). 23 pairs come from only 5 sources (inj2p4 10, inj1p4 6, inj1p1 5, prp1p3 1, prp1p2 1).
usage: python3 .../fig_xhole_box_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
from matplotlib.lines import Line2D as L
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]; DA = os.path.join(EX, "..", "..", "data")
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CPRE, CPOST = "#2166ac", "#b2182b"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
V = pd.read_csv(f"{DA}/cri_paired_D_v12.csv"); V = V[V.usable]; C = pd.read_csv(f"{DA}/cri_paired_D.csv")[["source", "obs", "tc_pre", "tc_post"]]; V = V.merge(C, on=["source", "obs"], how="left")
SRC = V.source.value_counts().index.tolist(); SC = dict(zip(SRC, ["#4d4d4d", "#e66101", "#5e3c99", "#1b9e77", "#b8860b"]))
nm = lambda k: k[:-2].upper() + "-" + k[-1]
P = [("T0", "T1", "log T (m²/s)", "a. Transmissivity"), ("S0", "S1", "log S (–)", "b. Storativity"), ("D0", "D1", "log D (m²/s)", "c. Diffusivity"), ("tc_pre", "tc_post", "log t$_c$ (s)", "d. Characteristic time")]
rng = np.random.default_rng(20261216); srcs = V.source.unique()
FW, FH = 150.0, 130.0; fig = plt.figure(figsize=(FW/25.4, FH/25.4)); axs = [fig.add_axes([x/FW, y/FH, 50/FW, 40/FH]) for y in (76, 20) for x in (18, 93)]
for ax, (a, b, yl, ttl) in zip(axs, P):
    x0, x1 = np.log10(V[a].values), np.log10(V[b].values); d = x1 - x0
    bp = ax.boxplot([x0, x1], positions=[0, 1], widths=0.42, patch_artist=True, showfliers=False, medianprops=dict(color=INK, lw=1.1), whiskerprops=dict(color=SPC, lw=0.8), capprops=dict(color=SPC, lw=0.8))
    for p_, c in zip(bp["boxes"], (CPRE, CPOST)): p_.set_facecolor(c); p_.set_alpha(0.25); p_.set_edgecolor(c)
    for i in range(len(V)):
        c = SC[V.source.values[i]]; j = (rng.random() - 0.5) * 0.12
        ax.plot([0.28 + j, 0.72 + j], [x0[i], x1[i]], c=c, lw=0.6, alpha=0.7, zorder=3)
        ax.scatter([0.28 + j, 0.72 + j], [x0[i], x1[i]], s=6, c=c, lw=0, zorder=4)
    bm = [np.mean(np.concatenate([d[V.source.values == s] for s in rng.choice(srcs, len(srcs))])) for _ in range(5000)]
    lo, hi = np.percentile(bm, [2.5, 97.5])
    ax.set_title(ttl, loc="left", fontsize=7, fontweight="bold", color=INK, pad=22)
    ax.text(0.0, 1.02, f"mean Δ {d.mean():+.2f}; paired t p {stats.ttest_rel(x1, x0).pvalue:.0e}; Wilcoxon p {stats.wilcoxon(d).pvalue:.0e}\nsource-cluster 95 % CI of mean Δ [{lo:+.2f}, {hi:+.2f}]",
            transform=ax.transAxes, fontsize=5.4, color=INK2, va="bottom")
    ax.set_xticks([0, 1]); ax.set_xticklabels(["before", "after"]); ax.set_ylabel(yl); ax.set_xlim(-0.45, 1.45)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.legend(handles=[L([], [], c=SC[s], lw=1.2, marker="o", ms=2.5, label=f"{nm(s)} ({int((V.source == s).sum())})") for s in SRC], title="source (pairs)", title_fontsize=6,
           loc="lower center", ncol=5, fontsize=6, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
