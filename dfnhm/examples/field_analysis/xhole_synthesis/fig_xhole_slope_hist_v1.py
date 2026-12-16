"""Cross-hole fitted parameters before vs after stimulation: quiet slopegraph + histograms (v1, 16 Dec 2026; isc_style).
DESCRIPTIVE; tests post hoc. Same 23 usable pairs as fig_xhole_box_v2 (data/cri_paired_D_v12.csv, t_c from data/cri_paired_D.csv).
Top: each pair a thin grey line; bold line joins the before/after means. Text: mean paired change in log10 (fold), pairs up, paired-t p.
Bottom: histograms of before and after values on common bins per parameter (Freedman-Diaconis width of the pooled 46 values),
with normal fits (mean, sd) scaled to counts.
usage (from dfnhm/examples): python3 field_analysis/xhole_synthesis/fig_xhole_slope_hist_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); import isc_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from matplotlib.patches import Patch
from scipy import stats
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]; DA = os.path.join(EX, "..", "..", "data")
S.apply()
V = pd.read_csv(f"{DA}/cri_paired_D_v12.csv"); V = V[V.usable].reset_index(drop=True)
V = V.merge(pd.read_csv(f"{DA}/cri_paired_D.csv")[["source", "obs", "tc_pre", "tc_post"]], on=["source", "obs"], how="left")
P = [("T0", "T1", "log T (m² s⁻¹)"), ("S0", "S1", "log S (–)"), ("D0", "D1", "log D (m² s⁻¹)"), ("tc_pre", "tc_post", "log t$_c$ (s)")]
GL = "#c4c4c4"; m_ = lambda s: s.replace("-", "−")
BW = []; fig = S.figure(180, 112); X0 = [16, 59, 102, 145]; W = 30
for i, (a, b, lab) in enumerate(P):
    x0, x1 = np.log10(V[a].values), np.log10(V[b].values); d = x1 - x0; allv = np.concatenate([x0, x1])
    lo_, hi_ = allv.min(), allv.max(); pad = 0.08 * (hi_ - lo_); lim = (lo_ - pad, hi_ + pad)
    # --- slopegraph
    ax = S.axes(fig, X0[i], 62, W, 36)
    for k in range(len(V)): ax.plot([0, 1], [x0[k], x1[k]], c=GL, lw=0.55, zorder=1, solid_capstyle="round")
    ax.scatter(np.zeros(len(V)), x0, s=5, c=GL, lw=0, zorder=2); ax.scatter(np.ones(len(V)), x1, s=5, c=GL, lw=0, zorder=2)
    ax.plot([0, 1], [x0.mean(), x1.mean()], c=S.INK, lw=1.5, zorder=3, solid_capstyle="round")
    ax.scatter([0], [x0.mean()], s=26, c=S.PRE, edgecolor="white", lw=0.6, zorder=4); ax.scatter([1], [x1.mean()], s=26, c=S.POST, edgecolor="white", lw=0.6, zorder=4)
    ax.set_xlim(-0.25, 1.25); ax.set_ylim(*lim); ax.set_xticks([0, 1]); ax.set_xticklabels(["before", "after"]); ax.set_ylabel(lab)
    for s_ in ax.spines.values(): s_.set_visible(True)
    p = stats.ttest_rel(x1, x0).pvalue; up = int((d > 0).sum()); bb = ax.get_position()
    fig.text(bb.x0, bb.y1 + 1.2 / 112, m_(f"Δlog {d.mean():+.2f} (×{10 ** d.mean():.2g}),  {up}/{len(d)} up\np = {S.fmt_p(p)}"),
             fontsize=5.8, color=S.INK, ha="left", va="bottom", linespacing=1.3)
    S.letter(ax, "abcd"[i], dx_mm=-12, dy_mm=6.5)
    # --- histograms
    hx = S.axes(fig, X0[i], 16, W, 30)
    q75, q25 = np.percentile(allv, [75, 25]); bw = 2 * (q75 - q25) / len(allv) ** (1 / 3)
    edges = np.arange(np.floor(lo_ / bw) * bw, hi_ + bw, bw); BW.append(bw)
    xs = np.linspace(edges[0], edges[-1], 300); ymax = 0
    for v, c in ((x0, S.PRE), (x1, S.POST)):
        n_, _, _ = hx.hist(v, bins=edges, histtype="stepfilled", color=c, alpha=0.18, lw=0)
        hx.hist(v, bins=edges, histtype="step", color=c, lw=0.9)
        mu, sd = v.mean(), v.std(ddof=1); y = len(v) * bw * stats.norm.pdf(xs, mu, sd); hx.plot(xs, y, c=c, lw=1.1)
        ymax = max(ymax, n_.max(), y.max())
    hx.set_xlim(edges[0], edges[-1]); hx.set_ylim(0, ymax * 1.12); hx.set_xlabel(lab); hx.set_ylabel("pairs" if i == 0 else "")
    hx.yaxis.set_major_locator(plt.MaxNLocator(4, integer=True)); hx.xaxis.set_major_locator(plt.MaxNLocator(4)); ax.yaxis.set_major_locator(plt.MaxNLocator(5))
    for s_ in hx.spines.values(): s_.set_visible(True)
    S.letter(hx, "efgh"[i], dx_mm=-12, dy_mm=1.5)
h = [L([], [], c=GL, lw=0.8, marker="o", ms=2.2, mec="none", label="pair (n = 23)"), L([], [], c=S.INK, lw=1.5, label="mean"),
     Patch(facecolor=S.PRE, alpha=0.35, edgecolor=S.PRE, label="before"), Patch(facecolor=S.POST, alpha=0.35, edgecolor=S.POST, label="after"),
     L([], [], c=S.INK2, lw=1.1, label="normal fit")]
fig.legend(handles=h, loc="lower left", ncol=5, fontsize=6, bbox_to_anchor=(15 / 180, 0.0), columnspacing=1.6, handlelength=1.8)
fig.text(178 / 180, 0.008, m_("23 pairs, 5 sources, 12 observers\nbin widths (Freedman–Diaconis): " + ", ".join(f"{w:.2f}" for w in BW)), fontsize=5.6, color=S.INK2, ha="right", va="bottom")
S.save(fig, OUT)
