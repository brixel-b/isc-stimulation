"""Conceptual figure v3: (a) geometry at threshold, (b) critical-path redistribution.
Schematic. Numbers in labels from figures_out/perc_inv1_summary.json (PERC1) and INV1 final summary.
Writes figures_out/concept_percolation_v3.{png,pdf,svg} (new names; nothing overwritten)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

OUT = "figures_out"
P = json.load(open(os.path.join(OUT, "perc_inv1_summary.json")))
g = P["G"]["all"]
for ext in ("png", "pdf", "svg"):
    assert not os.path.exists(f"{OUT}/concept_percolation_v3.{ext}")

plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
GREY = "#8a8a8a"; INK = "#222222"; SOFT = "#555555"
BLUE = "#2a6fb0"; RED = "#c8443a"; ORANGE = "#d98a1c"

fig = plt.figure(figsize=(7.1, 3.6))
axA = fig.add_axes([0.07, 0.17, 0.38, 0.72])
axB = fig.add_axes([0.53, 0.06, 0.45, 0.85])

# ---------------- (a) geometry ----------------
x = np.linspace(0.3, 2.2, 600)
y = np.where(x < 1, 0.0, 1 - np.exp(-((np.clip(x - 1, 0, None)) / 0.25) ** 0.55))
axA.plot(x, y, color=INK, lw=2)
axA.axvspan(0.3, 1.0, color="#efefef", zorder=0)
axA.axvspan(g["min"], g["max"], color="#9ec3e6", alpha=0.35, zorder=0, lw=0)
axA.axvline(1.0, color=GREY, lw=0.8)
yn = 1 - np.exp(-((0.04) / 0.25) ** 0.55)
axA.plot(1.04, yn, "o", ms=8, mfc="white", mec=INK, mew=1.6, zorder=5)
axA.plot(1.04, yn, "o", ms=4, color=RED, zorder=6)
axA.annotate("natural state = post-stimulation\n(same p; conductive threshold T*\nunchanged, PERC1 P2)",
             xy=(1.06, yn), xytext=(1.25, 0.18), fontsize=7, color=INK,
             arrowprops=dict(arrowstyle="-", color=SOFT, lw=0.7))
axA.text(0.33, 0.93, "disconnected", fontsize=7.5, color=SOFT, va="top")
axA.text(1.0 + 0.02, 0.98, f"calibrated 2D networks\np/p$_c$ = {g['median']:.2f}\n[{g['min']:.2f}–{g['max']:.2f}], n = 14",
         fontsize=7, color=BLUE, va="top")
axA.set_xlim(0.3, 2.2); axA.set_ylim(-0.03, 1.05)
axA.set_xticks([0.5, 1, 1.5, 2]); axA.set_xticklabels(["0.5", "p$_c$", "1.5", "2"])
axA.set_yticks([])
axA.set_xlabel("fracture density relative to threshold, p/p$_c$")
axA.set_ylabel("network connectivity")
axA.set_title("a  Geometry: why the system is sensitive", loc="left", fontsize=8.5, fontweight="bold")
for s in axA.spines.values(): s.set_color(GREY); s.set_linewidth(0.7)
axA.tick_params(colors=SOFT, width=0.7)

# ---------------- (b) critical-path schematic ----------------
axB.set_xlim(0, 10); axB.set_ylim(0, 10); axB.axis("off")
axB.set_title("b  Stimulation: redistribution along existing paths", loc="left",
              fontsize=8.5, fontweight="bold")
# tunnel (drained boundary)
axB.add_patch(Rectangle((9.0, 1.2), 0.55, 7.2, color="#d9d9d9", lw=0))
axB.text(9.27, 8.65, "tunnel\n(drain)", ha="center", fontsize=7, color=SOFT)

nodes = {"I": (1.2, 5.2), "A": (4.0, 8.0), "B": (4.2, 3.0), "J": (6.4, 5.4),
         "K": (6.6, 2.0), "T1": (9.0, 5.4), "T2": (9.0, 2.0), "W": (2.4, 1.5)}
def seg(a, b, lw, col, ls="-", z=2):
    (x0, y0), (x1, y1) = nodes[a], nodes[b]
    axB.plot([x0, x1], [y0, y1], color=col, lw=lw, ls=ls, solid_capstyle="round", zorder=z)

# background backbone, unchanged
seg("I", "A", 2.2, "#7a7a7a"); seg("A", "J", 2.2, "#7a7a7a")
seg("I", "B", 2.2, "#7a7a7a"); seg("B", "K", 1.6, "#7a7a7a")
seg("K", "T2", 1.6, "#7a7a7a")
# weak link setting T* (unchanged)
seg("B", "W", 1.0, "#7a7a7a", ls=(0, (2, 1.5)))
axB.text(2.15, 2.25, "weak link sets T*\n(unchanged)", fontsize=6.5, color=SOFT, ha="right")
# S3.1: pre (thin) + post (thick red) — drain towards tunnel
seg("J", "T1", 6.5, RED, z=3); seg("J", "T1", 2.2, "#7a7a7a", z=4)
seg("B", "J", 6.5, RED, z=3); seg("B", "J", 2.2, "#7a7a7a", z=4)
axB.text(7.7, 6.15, "S3.1\n+0.4 log T", color=RED, fontsize=7, ha="center", fontweight="bold")

for k, (xx, yy) in nodes.items():
    if k.startswith("T"): continue
    axB.plot(xx, yy, "o", ms=4, color=INK, zorder=6)
axB.plot(*nodes["I"], "v", ms=9, color=INK, zorder=7)
axB.text(nodes["I"][0] - 0.2, nodes["I"][1] + 0.55, "injection\ninterval", fontsize=7, ha="center")

# observation points with D changes
axB.plot(*nodes["A"], "o", ms=9, mfc="white", mec=BLUE, mew=1.6, zorder=7)
axB.text(nodes["A"][0] + 0.35, nodes["A"][1] + 0.25,
         "obs. A: low D$_0$\nΔlog D > 0", fontsize=7, color=BLUE)
axB.plot(*nodes["K"], "o", ms=9, mfc="white", mec=ORANGE, mew=1.6, zorder=7)
axB.text(nodes["K"][0] - 0.2, nodes["K"][1] - 1.05,
         "obs. B: high D$_0$\nΔlog D < 0 (flow captured)", fontsize=7, color=ORANGE, ha="center")

# rerouting arrows
arr = dict(arrowstyle="-|>", mutation_scale=9, lw=1.1)
axB.add_patch(FancyArrowPatch((5.0, 4.0), (7.6, 5.0), connectionstyle="arc3,rad=-0.25",
                              color=RED, **arr, zorder=8))
axB.text(5.3, 4.85, "rerouted\nto tunnel", fontsize=6.5, color=RED)

# legend-ish key
axB.plot([0.3, 1.0], [9.5, 9.5], color="#7a7a7a", lw=2.2)
axB.text(1.15, 9.5, "existing path, unchanged", va="center", fontsize=6.5, color=SOFT)
axB.plot([4.9, 5.6], [9.5, 9.5], color=RED, lw=5)
axB.text(5.75, 9.5, "transmissivity increase", va="center", fontsize=6.5, color=SOFT)

# inset: local transient crossing at the interval
ins = fig.add_axes([0.555, 0.12, 0.16, 0.22])
t = np.linspace(0, 10, 400)
lk = 0.0 + np.where((t > 3) & (t < 5), 1.3 * np.exp(-((t - 3.4) / 0.9) ** 2) + 0.7, 0) \
     + np.where(t >= 5, 0.7 * np.exp(-(t - 5) / 0.8), 0)
ins.plot(t, lk, color=INK, lw=1.2)
ins.axhline(1.0, color=INK, ls="--", lw=0.8)
ins.axvspan(3, 5, color="#dbe8f5", lw=0)
ins.text(9.8, 1.08, "k$_c$", ha="right", fontsize=6.5)
ins.errorbar(9.3, 0.35, yerr=0.5, fmt="o", ms=3.5, color=RED, lw=0.8, capsize=1.5)
ins.set_xticks([]); ins.set_yticks([])
ins.set_xlabel("time →", fontsize=6.5, labelpad=1); ins.set_ylabel("log k", fontsize=6.5, labelpad=1)
ins.set_title("interval: local, transient\ncrossing during stimulation", fontsize=6.3, pad=2)
for s in ins.spines.values(): s.set_color(GREY); s.set_linewidth(0.7)

fig.text(0.53, 0.005, "Schematic. Residual interval change not resolved by INV1 (error bar); "
         "only S3.1 is robust (14/14 networks).", fontsize=6, color=SOFT)

for ext in ("png", "pdf", "svg"):
    fig.savefig(f"{OUT}/concept_percolation_v3.{ext}", dpi=300)
print("ok")
