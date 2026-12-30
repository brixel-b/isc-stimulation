"""fig_onsetscale_v2 (30 Dec 2026, display of the pre-registered onsetscale results; no new numbers): one figure (v1 panel c labels crowded panel b).
fig_onsetscale_v1: within-source onset-distance scaling, field and model, before and after, and the exponents against percolation.
fig_critbond_types_v1: fracture types of model critical bonds and bridges, and the percolation parameter per network.
usage (from dfnhm/examples): python3 -I -B field_analysis/onset/fig_onsetscale_v1.py"""
import os, sys, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path.insert(0, os.path.join(EX, "field_analysis")); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
FIG = os.path.join(ROOT, "figures_out", "paper"); S1 = os.path.join(FIG, "fig_onsetscale_v2")
assert not os.path.exists(S1 + ".png")
O = os.path.join(EX, "out", "onsetscale"); R = json.load(open(os.path.join(O, "o_results.json"), encoding="utf-8"))
D = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
CS = json.load(open(os.path.join(O, "c_summary.json"), encoding="utf-8")); CP = json.load(open(os.path.join(O, "c_perc.json"), encoding="utf-8"))

# ---------------- figure 1 ----------------
# Changed: panel c moved right with room for its labels; reference labels moved to the top of panel c.
# Shows: Onset scaling within sources: (a, b) source-centred log onset time against source-centred log distance, field and model, before
#   (blue) and after (red), with the within-source fitted slopes; (c) the exponents b with 95 % intervals against normal diffusion (2) and
#   2D percolation (backbone 2.63, cluster 2.87). Field b 0.55 before and 1.44 after; model 0.63 and 0.74; all below 2.
# Methods:
# 1. Onsets: field from the ON test, model as the 9-network median (out/onset_distance_v1.csv); r = distance between interval midpoints.
# 2. For each source, log10 t and log10 r are centred on that source's means, so source-to-source offsets drop out.
# 3. Lines: the within-source (source fixed-effects) slope b from the pre-registered onsetscale part O; sources with one pair are dropped.
# 4. Intervals: 95 % cluster bootstrap over sources (4000 draws); r > 10 m subset in (c) with open symbols.
ST.apply(); W, H = 180.0, 70.0; fig = ST.figure(W, H)
for j, (who, col_t) in enumerate((("field", "t_field"), ("model", "t_med"))):
    ax = ST.axes(fig, 14 + j * 52, 14, 44, 46)
    for camp, col in (("before", ST.PRE), ("after", ST.POST)):
        U = D[(D.campaign == camp) & np.isfinite(D[col_t]) & (D[col_t] > 0)].copy()
        U = U.groupby("source").filter(lambda g: len(g) >= 2)
        x = np.log10(U.r); y = np.log10(U[col_t]); xc = x - x.groupby(U.source).transform("mean"); yc = y - y.groupby(U.source).transform("mean")
        ax.plot(xc, yc, "o", ms=2.6, mfc=col, mec="white", mew=0.3, alpha=0.75, ls="")
        b = R[f"all/{who}/{camp}"]["b_within"]; xx = np.array([-0.55, 0.55]); ax.plot(xx, b * xx, c=col, lw=1.2)
    xx = np.array([-0.55, 0.55]); ax.plot(xx, 2 * xx, c=ST.INK2, lw=0.7, ls=(0, (3, 2)))
    ax.set_xlim(-0.6, 0.6); ax.set_ylim(-1.6, 1.6); ax.axhline(0, c=ST.INK2, lw=0.3); ax.axvline(0, c=ST.INK2, lw=0.3)
    ax.set_xlabel("log₁₀ r − source mean"); ax.set_ylabel("log₁₀ t_on − source mean" if j == 0 else "")
    if j: ax.set_yticklabels([])
    ax.set_title("field (onsets, ON test)" if j == 0 else "model (9-network median)", loc="left", fontsize=7, pad=3)
    ST.letter(ax, "ab"[j])
ax = ST.axes(fig, 140, 14, 37, 46)
items = [("field", "before"), ("field", "after"), ("model", "before"), ("model", "after")]
for i, (who, camp) in enumerate(items):
    col = ST.PRE if camp == "before" else ST.POST
    for sub, mk, dy in (("all", "o", 0.0), ("r_gt_10m", "o", 0.22)):
        v = R[f"{sub}/{who}/{camp}"]; yy = i + dy
        ax.plot([v["lo"], v["hi"]], [yy, yy], c=col, lw=1.0 if sub == "all" else 0.6)
        ax.plot(v["b_within"], yy, mk, ms=3.6 if sub == "all" else 3.0, mfc=col if sub == "all" else "white", mec=col, mew=0.8)
ax.axvspan(2.63, 2.87, color="#bbbbbb", alpha=0.45, lw=0); ax.axvline(2, c=ST.INK2, lw=0.7, ls=(0, (3, 2)))
ax.text(3.0, -0.35, "2D percolation", ha="left", va="top", fontsize=5.3, color=ST.INK2); ax.text(1.85, -0.35, "normal", ha="right", va="top", fontsize=5.3, color=ST.INK2)
ax.set_yticks(range(4)); ax.set_yticklabels([f"{w} {c}" for w, c in items]); ax.set_ylim(3.55, -0.75)
ax.set_xlim(-3.5, 7); ax.set_xlabel("onset exponent b (t_on ∝ r^b)"); ax.set_title("within-source exponent", loc="left", fontsize=7, pad=3)
ST.letter(ax, "c", dx_mm=-30)
h = [Line2D([], [], ls="", marker="o", ms=3.4, mfc=ST.PRE, mec="white", label="before"), Line2D([], [], ls="", marker="o", ms=3.4, mfc=ST.POST, mec="white", label="after"),
     Line2D([], [], c=ST.INK2, lw=0.7, ls=(0, (3, 2)), label="t ∝ r² (normal diffusion)"),
     Line2D([], [], ls="", marker="o", ms=3.4, mfc="white", mec=ST.INK, label="pairs > 10 m only (c)")]
fig.legend(handles=h, loc="lower left", ncol=4, fontsize=5.8, bbox_to_anchor=(12 / W, 0.5 / H), frameon=False, columnspacing=1.2, handletextpad=0.3)
ST.save(fig, S1); plt.close(fig)
print("saved", S1)
