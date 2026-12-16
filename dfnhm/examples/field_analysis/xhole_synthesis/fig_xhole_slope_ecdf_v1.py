"""Cross-hole fitted parameters before vs after stimulation: quiet slopegraph + cumulative distributions (slope_ecdf v1, 16 Dec 2026; isc_style).
DESCRIPTIVE; tests post hoc. Same 23 usable pairs as fig_xhole_box_v2 (data/cri_paired_D_v12.csv, t_c from data/cri_paired_D.csv).
Top: each pair a thin grey line; bold line joins the before/after means. Text: mean paired change in log10 (fold), pairs up, paired-t p.
Panel text p = intercept test of the mixed model d ~ 1 + (1|source), Kenward-Roger df (out/xst/result.json, XST).
Bottom: empirical cumulative distributions of the before and after values; dashed = medians. No fitted distributions.
usage (from dfnhm/examples): python3 field_analysis/xhole_synthesis/fig_xhole_slope_ecdf_v1.py <out stem>"""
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
import json; XST = json.load(open(os.path.join(DA, "..", "out", "xst", "result.json"))); KEY = ["T", "S", "D", "tc"]
fig = S.figure(180, 112); X0 = [16, 59, 102, 145]; W = 30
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
    lm = XST[KEY[i]]["lmm"]; p = lm["p"]; up = int((d > 0).sum()); bb = ax.get_position()
    fig.text(bb.x0, bb.y1 + 1.2 / 112, m_(f"Δlog {d.mean():+.2f} (×{10 ** d.mean():.2g}),  {up}/{len(d)} up\nmixed model p = {S.fmt_p(p)}  (df {lm['df_KR']:.1f})"),
             fontsize=5.8, color=S.INK, ha="left", va="bottom", linespacing=1.3)
    S.letter(ax, "abcd"[i], dx_mm=-12, dy_mm=6.5)
    # --- empirical cumulative distributions (no fitted model)
    hx = S.axes(fig, X0[i], 16, W, 30)
    for v, c in ((x0, S.PRE), (x1, S.POST)):
        xs_ = np.sort(v); hx.step(np.r_[lim[0], xs_, lim[1]], np.r_[0, np.arange(1, len(v) + 1) / len(v), 1], where="post", c=c, lw=1.1)
        hx.plot([np.median(v)] * 2, [0, 0.5], c=c, lw=0.6, ls=(0, (2, 1.5)))
    hx.axhline(0.5, c=GL, lw=0.5, zorder=0)
    hx.set_xlim(*lim); hx.set_ylim(0, 1.03); hx.set_xlabel(lab); hx.set_ylabel("fraction of pairs" if i == 0 else "")
    hx.xaxis.set_major_locator(plt.MaxNLocator(4)); hx.set_yticks([0, 0.5, 1]); ax.yaxis.set_major_locator(plt.MaxNLocator(5))
    for s_ in hx.spines.values(): s_.set_visible(True)
    S.letter(hx, "efgh"[i], dx_mm=-12, dy_mm=1.5)
h = [L([], [], c=GL, lw=0.8, marker="o", ms=2.2, mec="none", label="pair (n = 23)"), L([], [], c=S.INK, lw=1.5, label="mean"),
     L([], [], c=S.PRE, lw=1.1, label="before"), L([], [], c=S.POST, lw=1.1, label="after"),
     L([], [], c=S.INK2, lw=0.6, ls=(0, (2, 1.5)), label="median")]
fig.legend(handles=h, loc="lower left", ncol=5, fontsize=6, bbox_to_anchor=(15 / 180, 0.0), columnspacing=1.6, handlelength=1.8)
fig.text(178 / 180, 0.008, "23 pairs, 5 sources, 12 observers\np: change ~ 1 + (1 | source), Kenward–Roger df", fontsize=5.6, color=S.INK2, ha="right", va="bottom")
S.save(fig, OUT)
