"""Cross-hole fitted parameters before vs after stimulation, paired (v2, 16 Dec 2026; rebuilt on isc_style to the Fig. 1 v24 standard).
DESCRIPTIVE; tests post hoc. 23 usable pairs (quality A/B both campaigns) of data/cri_paired_D_v12.csv (Theis fits, common windows) and
t_c from data/cri_paired_D.csv. Lines join each pair, coloured by source; open = before, filled = after. Slim boxes: median, quartiles,
whiskers 1.5 IQR. Δ = mean paired change in log10; p = paired t on log values; CI = 95 % bootstrap of the mean change resampling whole
sources (5000 draws, seed 20261216).
usage (from dfnhm/examples): python3 field_analysis/xhole_synthesis/fig_xhole_box_v2.py <out stem>"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); import isc_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy import stats
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]; DA = os.path.join(EX, "..", "..", "data")
S.apply()
V = pd.read_csv(f"{DA}/cri_paired_D_v12.csv"); V = V[V.usable].reset_index(drop=True)
V = V.merge(pd.read_csv(f"{DA}/cri_paired_D.csv")[["source", "obs", "tc_pre", "tc_post"]], on=["source", "obs"], how="left")
SRC = V.source.value_counts().index.tolist(); SCOL = dict(zip(SRC, S.QUAL)); nm = lambda k: k[:-2].upper() + "-" + k[-1]
P = [("T0", "T1", "log T (m² s⁻¹)"), ("S0", "S1", "log S (–)"), ("D0", "D1", "log D (m² s⁻¹)"), ("tc_pre", "tc_post", "log t$_c$ (s)")]
rng = np.random.default_rng(20261216); srcs = V.source.unique()
jit = (np.argsort(np.argsort(V.index.values * 7919 % 23)) / 22 - 0.5) * 0.14          # fixed, deterministic horizontal offset per pair
fig = S.figure(180, 70); X0 = [16, 59, 102, 145]
for i, (a, b, yl) in enumerate(P):
    ax = S.axes(fig, X0[i], 17, 30, 38)
    x0, x1 = np.log10(V[a].values), np.log10(V[b].values); d = x1 - x0
    for k in range(len(V)):
        c = SCOL[V.source[k]]; xa, xb = 0 + jit[k], 1 + jit[k]
        ax.plot([xa, xb], [x0[k], x1[k]], c=c, lw=0.7, alpha=0.75, zorder=2, solid_capstyle="round")
        ax.scatter(xa, x0[k], s=11, facecolor="white", edgecolor=c, lw=0.8, zorder=3); ax.scatter(xb, x1[k], s=11, facecolor=c, edgecolor="white", lw=0.4, zorder=3)
    for pos, v, c in ((-0.36, x0, S.PRE), (1.36, x1, S.POST)):
        bp = ax.boxplot(v, positions=[pos], widths=0.16, showfliers=False, patch_artist=True, medianprops=dict(color=c, lw=1.4),
                        boxprops=dict(facecolor="white", edgecolor=c, lw=0.8), whiskerprops=dict(color=c, lw=0.8), capprops=dict(color=c, lw=0.8))
    lo_, hi_ = min(x0.min(), x1.min()), max(x0.max(), x1.max()); pad = 0.08 * (hi_ - lo_)
    ax.set_ylim(lo_ - pad, hi_ + pad); ax.set_xlim(-0.6, 1.6); ax.set_xticks([0, 1]); ax.set_xticklabels(["before", "after"]); ax.set_ylabel(yl)
    for s_ in ax.spines.values(): s_.set_visible(True)
    bm = [np.mean(np.concatenate([d[V.source.values == s] for s in rng.choice(srcs, len(srcs))])) for _ in range(5000)]; lo, hi = np.percentile(bm, [2.5, 97.5])
    p = stats.ttest_rel(x1, x0).pvalue; up = int((d > 0).sum())
    bb = ax.get_position()
    fig.text(bb.x0, bb.y1 + 1.2 / 70, (f"Δlog = {d.mean():+.2f} (×{10 ** d.mean():.2g}), {up}/{len(d)} up\np = {S.fmt_p(p)};  CI {lo:+.2f} to {hi:+.2f}").replace("-", "−"),
             fontsize=5.6, color=S.INK, ha="left", va="bottom", linespacing=1.3)
    S.letter(ax, "abcd"[i], dx_mm=-12, dy_mm=8.5)
h = [L([], [], c=SCOL[s], lw=0.9, marker="o", ms=3.2, mfc=SCOL[s], mec="white", mew=0.4, label=f"{nm(s)} ({int((V.source == s).sum())})") for s in SRC]
fig.legend(handles=h, title="source interval (pairs)", title_fontsize=6, loc="lower left", ncol=5, fontsize=6, bbox_to_anchor=(15 / 180, 0.0), columnspacing=1.2, handlelength=1.8)
fig.text(178 / 180, 0.022, "open: before · filled: after;  box: median, quartiles, 1.5 IQR\nCI: 95 % range of mean Δlog, resampling whole sources\nn = 23 pairs, 5 sources, 12 observers", fontsize=5.6, color=S.INK2, ha="right", va="bottom", linespacing=1.3)
S.save(fig, OUT)
