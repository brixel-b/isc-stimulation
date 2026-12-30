"""fig_onsetscale_v1 (30 Dec 2026, display of the pre-registered onsetscale results; no new numbers): two figures.
fig_onsetscale_v1: within-source onset-distance scaling, field and model, before and after, and the exponents against percolation.
fig_critbond_types_v1: fracture types of model critical bonds and bridges, and the percolation parameter per network.
usage (from dfnhm/examples): python3 -I -B field_analysis/onset/fig_onsetscale_v1.py"""
import os, sys, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path.insert(0, os.path.join(EX, "field_analysis")); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
FIG = os.path.join(ROOT, "figures_out", "paper"); S1, S2 = os.path.join(FIG, "fig_onsetscale_v1"), os.path.join(FIG, "fig_critbond_types_v1")
assert not os.path.exists(S1 + ".png") and not os.path.exists(S2 + ".png")
O = os.path.join(EX, "out", "onsetscale"); R = json.load(open(os.path.join(O, "o_results.json"), encoding="utf-8"))
D = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
CS = json.load(open(os.path.join(O, "c_summary.json"), encoding="utf-8")); CP = json.load(open(os.path.join(O, "c_perc.json"), encoding="utf-8"))

# ---------------- figure 1 ----------------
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
    ax = ST.axes(fig, 14 + j * 58, 14, 46, 46)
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
ax = ST.axes(fig, 132, 14, 44, 46)
items = [("field", "before"), ("field", "after"), ("model", "before"), ("model", "after")]
for i, (who, camp) in enumerate(items):
    col = ST.PRE if camp == "before" else ST.POST
    for sub, mk, dy in (("all", "o", 0.0), ("r_gt_10m", "o", 0.22)):
        v = R[f"{sub}/{who}/{camp}"]; yy = i + dy
        ax.plot([v["lo"], v["hi"]], [yy, yy], c=col, lw=1.0 if sub == "all" else 0.6)
        ax.plot(v["b_within"], yy, mk, ms=3.6 if sub == "all" else 3.0, mfc=col if sub == "all" else "white", mec=col, mew=0.8)
ax.axvspan(2.63, 2.87, color="#bbbbbb", alpha=0.45, lw=0); ax.axvline(2, c=ST.INK2, lw=0.7, ls=(0, (3, 2)))
ax.text(3.0, 3.45, "2D percolation", ha="left", va="bottom", fontsize=5.3, color=ST.INK2); ax.text(1.85, 3.45, "normal", ha="right", va="bottom", fontsize=5.3, color=ST.INK2)
ax.set_yticks(range(4)); ax.set_yticklabels([f"{w} {c}" for w, c in items]); ax.set_ylim(3.55, -0.45)
ax.set_xlim(-3.5, 7); ax.set_xlabel("onset exponent b (t_on ∝ r^b)"); ax.set_title("within-source exponent", loc="left", fontsize=7, pad=3)
ST.letter(ax, "c", dx_mm=-26)
h = [Line2D([], [], ls="", marker="o", ms=3.4, mfc=ST.PRE, mec="white", label="before"), Line2D([], [], ls="", marker="o", ms=3.4, mfc=ST.POST, mec="white", label="after"),
     Line2D([], [], c=ST.INK2, lw=0.7, ls=(0, (3, 2)), label="t ∝ r² (normal diffusion)"),
     Line2D([], [], ls="", marker="o", ms=3.4, mfc="white", mec=ST.INK, label="pairs > 10 m only (c)")]
fig.legend(handles=h, loc="lower left", ncol=4, fontsize=5.8, bbox_to_anchor=(12 / W, 0.5 / H), frameon=False, columnspacing=1.2, handletextpad=0.3)
ST.save(fig, S1); plt.close(fig)

# ---------------- figure 2 ----------------
# Shows: Fracture types in the 9 model networks: (a) share of critical bonds by fracture type for field pairs before stimulation, for
#   stimulated interval to bridge target before and after, and of bridge segments; (b) percolation parameter of the background per network
#   against the isotropic 2D threshold. Critical bonds are mostly fault-core segments (63 % for field pairs); bridges mostly short
#   background fractures (69 %); background parameter 5.6-6.4, at the threshold 5.6.
# Methods:
# 1. Networks: the 9 field-like v16u8 networks, segment apertures before (pre') and after (GK9o2m) from out/scen_gk9_v28.
# 2. Critical bond: weakest segment on the widest (maximum-bottleneck) path, ties broken by rounded log T then segment id.
# 3. Type: fracture population from the generator; background split at 8 m length; bridges = K9o2 segments on the after widest path.
# 4. Percolation parameter: sum of squared clipped lengths over domain area (background); damage strips of half-width 3 beta (S1, S3).
ST.apply(); W, H = 180.0, 62.0; fig = ST.figure(W, H)
CLS = ["core", "background-long", "background-short", "damage"]; LAB = {"core": "fault core", "background-long": "background ≥ 8 m", "background-short": "background < 8 m", "damage": "damage zone"}
CC = {"core": "#555555", "background-long": ST.QUAL[0], "background-short": ST.QUAL[4], "damage": ST.QUAL[1]}
rows = [("field pairs, critical bond before", CS["C1b_field_pairs_before"]), ("stimulated → target, before", CS["C1a_before"]),
        ("stimulated → target, after", CS["C1a_after"]), ("bridge segments (after)", CS["C2_bridges"])]
ax = ST.axes(fig, 52, 14, 66, 40)
for i, (lab, d) in enumerate(rows):
    left = 0.0
    for c in CLS:
        v = d["shares"].get(c, 0.0)
        ax.barh(i, v, left=left, color=CC[c], height=0.62, lw=0)
        if v >= 0.09: ax.text(left + v / 2, i, f"{100 * v:.0f}", ha="center", va="center", fontsize=5.3, color="white")
        left += v
    ax.text(1.01, i, f"n {d['n']}", va="center", fontsize=5.3, color=ST.INK2)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows]); ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_xlim(0, 1); ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_xticklabels(["0", "25", "50", "75", "100"]); ax.set_xlabel("share (%)")
ax.set_title("fracture type, 9 model networks", loc="left", fontsize=7, pad=3); ST.letter(ax, "a", dx_mm=-48)
h = [plt.Rectangle((0, 0), 1, 1, color=CC[c], lw=0, label=LAB[c]) for c in CLS]
fig.legend(handles=h, loc="lower left", ncol=4, fontsize=5.8, bbox_to_anchor=(50 / W, 0.5 / H), frameon=False, columnspacing=1.0, handletextpad=0.4)
ax = ST.axes(fig, 136, 14, 42, 40)
seeds = list(CP["per_network"].keys())
for k, (key, lab, col) in enumerate((("background", "background", ST.QUAL[0]), ("damage_S1", "S1 damage", ST.FAULT["S1"]), ("damage_S3", "S3 damage", ST.FAULT["S3"]))):
    v = [CP["per_network"][s][key] for s in seeds]; xj = k + np.linspace(-0.18, 0.18, len(v))
    ax.plot(xj, v, "o", ms=2.8, mfc=col, mec="white", mew=0.3, ls=""); ax.plot([k - 0.28, k + 0.28], [np.median(v)] * 2, c=ST.INK, lw=1.0)
ax.axhline(5.6, c=ST.INK2, lw=0.7, ls=(0, (3, 2))); ax.text(2.45, 5.75, "isotropic 2D\nthreshold 5.6", ha="right", va="bottom", fontsize=5.3, color=ST.INK2)
ax.set_xticks(range(3)); ax.set_xticklabels(["back-\nground", "S1\ndamage", "S3\ndamage"]); ax.set_xlim(-0.5, 2.5); ax.set_ylim(0, 8)
ax.set_ylabel("percolation parameter Σl²/A"); ax.set_title("per network (n 9)", loc="left", fontsize=7, pad=3); ST.letter(ax, "b", dx_mm=-13)
ST.save(fig, S2); plt.close(fig); print("saved", S1, S2)
