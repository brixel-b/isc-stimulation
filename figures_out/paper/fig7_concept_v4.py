"""Paper Fig. 7 (draft v4, 24 Dec 2026; v4: boxes fitted to their text; v3: boxes updated to the 24 Dec field and model results, house wording, isc_style.save checks;
v2: constrictions end exactly on the backbone, straight backbone, smaller boxes): conceptual synthesis (schematic, not to scale, no data plotted).
Before: a connected backbone along the S3 fault zone, outlined by seismicity; S1 fault-zone fractures poorly connected to it through tight constrictions.
After: stimulation opens the constrictions largely aseismically; S1 fractures join the main backbone, which keeps its route.
Numbers in the boxes: field TW fits and ON onsets (RESULTS.md, 22-24 Dec), field_gained_on_v1; models: scen_v3-v6 and constriction_v1 (24 Dec)."""
import os, sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'dfnhm', 'examples', 'field_analysis')); import isc_style as ST
OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
plt.rcParams.update({"font.size": 7})
S1, S3, BB, NEW, INK = "#e66101", "#2e8b3a", "#8e44ad", "#d7301f", "#222222"
rng = np.random.default_rng(7)
fig = plt.figure(figsize=(180/25.4, 95/25.4))
def panel(x0, post, title):
    ax = fig.add_axes([x0, 0.30, 0.47, 0.62]); ax.set_xlim(0, 10); ax.set_ylim(0, 7); ax.set_aspect("equal"); ax.axis("off"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_patch(Polygon([[0.2, 6.6], [1.2, 6.6], [9.8, 0.6], [8.8, 0.6]], closed=True, fc="#eef6ee", ec="none"))          # S3 zone (brittle-ductile)
    for y0 in (5.2, 3.6, 2.0):                                                                                                    # S1 zones (ductile)
        ax.add_patch(Polygon([[0.2, y0 + 0.25], [9.8, y0 - 1.0], [9.8, y0 - 1.4], [0.2, y0 - 0.15]], closed=True, fc="#fdeee2", ec="none"))
    t = rng.uniform(0, 1, 420); ex = 0.7 + 8.6*t + rng.normal(0, 0.35, t.size); ey = 6.6 - 6.0*t + rng.normal(0, 0.35, t.size)
    ax.scatter(ex, ey, s=1.2, c=S3, alpha=0.5, lw=0)                                                                              # dense seismicity along S3
    t = rng.uniform(0, 1, 14); ax.scatter(1 + 8*t, 3.3 - 1.0*t + rng.normal(0, 0.15, t.size), s=1.6, c=S1, alpha=0.7, lw=0)     # sparse events on S1
    ax.plot([0.7, 9.3], [6.6, 0.6], c=BB, lw=2.6, solid_capstyle="round", zorder=4)               # main backbone (straight)
    m_ = -6.0/8.6
    for y0, xa in ((5.2, 0.4), (3.6, 1.0), (2.0, 1.6)):                                                                          # S1 fractures (marginal)
        a_ = y0 + 0.05; xc = (a_ - 6.6 + m_*0.7)/(m_ + 0.13); yc = a_ - 0.13*xc; xb = xc - 0.7; yb = a_ - 0.13*xb                # xc: crossing with the backbone
        ax.plot([xa, xb], [a_ - 0.13*xa, yb], c="#7a7a7a", lw=1.2, zorder=3)
        ax.plot([xb, xc], [yb, yc], c=NEW if post else "#7a7a7a", lw=2.2 if post else 0.5, ls="-" if post else (0, (1.5, 1.5)), zorder=5)
        if not post: ax.plot(xb + 0.35, yb - 0.045, "x", c=INK, ms=4, mew=1.0, zorder=6)
    for p in ((0.9, 5.05), (1.5, 3.45), (2.1, 1.82)): ax.plot(*p, "o", ms=4, mfc="white", mec=INK, mew=0.8, zorder=7)
    ax.text(0.2, 6.85, title, fontsize=7.5, fontweight="bold", va="bottom")
    ax.text(6.4, 4.4, "S3 zone:\ndense seismicity", fontsize=6.2, color=S3); ax.text(0.15, 0.35, "S1 zones: few events", fontsize=6.2, color=S1)
    if post: ax.text(3.6, 5.55, "constrictions opened, largely\naseismic: added responses", fontsize=6.2, color=NEW)
    else: ax.text(3.0, 5.55, "tight constrictions:\nmarginal fractures", fontsize=6.2, color=INK)
panel(0.01, False, "a. Before stimulation"); panel(0.52, True, "b. After stimulation")
fig.add_artist(matplotlib.patches.FancyArrowPatch((0.475, 0.61), (0.525, 0.61), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=12, color="#555555", lw=1.2))
box = [("Field, cross-hole: onsets ×1.55 earlier;\nD ×2.2, T ×1.5, apparent S ×0.66", 0.02),
       ("Field: 15 of 110 silent pairs gained a response;\nS1 intervals Δlog T 1.9–3.3 with few events", 0.35),
       ("2D models: opened constrictions add responses\nand raise T, but no net earlier onset, no S drop", 0.68)]
for s, x in box:
    fig.add_artist(FancyBboxPatch((x, 0.105), 0.30, 0.085, boxstyle="round,pad=0.008", transform=fig.transFigure, fc="#f6f6f6", ec="#bbbbbb", lw=0.6))
    fig.text(x + 0.012, 0.175, s, fontsize=6.2, va="top", color=INK)
fig.text(0.99, 0.255, "schematic, not to scale", ha="right", fontsize=5.8, color="#777777")
leg = [matplotlib.lines.Line2D([], [], c=BB, lw=2.4, label="main backbone (route unchanged)"), matplotlib.lines.Line2D([], [], c="#7a7a7a", lw=1.2, label="marginal S1 fracture"),
       matplotlib.lines.Line2D([], [], c=NEW, lw=2.2, label="opened constriction"), matplotlib.lines.Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=INK, label="test interval")]
fig.legend(handles=leg, loc="upper center", ncol=4, fontsize=6.2, frameon=False, bbox_to_anchor=(0.5, 0.31))
ST.save(fig, OUT); print("saved", OUT)
