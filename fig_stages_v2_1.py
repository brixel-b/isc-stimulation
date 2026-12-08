"""Four-stage mechanism schematic, v2 (after PERC1/INV1/ADJ1).
Changes vs the user's original: tunnel drawn as drain in all panels; residual keeps the
natural topology (no new links); existing paths strengthened (S3.1) and others weakened
(redistribution); unsupported features marked '?'.
Writes figures_out/concept_stages_v2_1.{png,pdf,svg} (new names)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

OUT = "figures_out"
for e in ("png", "pdf", "svg"):
    assert not os.path.exists(f"{OUT}/concept_stages_v2_1.{e}")

plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
DARK = "#2f4f86"; LIGHT = "#5b8fd6"; WEAK = "#9fb0cc"; GREEN = "#1f9e74"
ORANGE = "#d9771c"; SOFT = "#666666"; PURPLE = "#8a6bb8"

N = {0: (1.0, 7.0), 1: (3.0, 8.7), 2: (5.6, 7.6), 3: (7.4, 8.9), 4: (8.2, 6.4),
     5: (1.5, 4.3), 6: (3.5, 5.9), 7: (6.5, 4.8), 8: (4.4, 2.9), 9: (8.0, 3.0),
     10: (1.3, 1.5), 11: (4.9, 0.9), 12: (7.4, 1.2),
     "Ta": (9.35, 6.4), "Tb": (9.35, 3.0)}
BH = (6, 8)  # borehole intervals

# natural state: (edge, width, style)  style: s=solid, d=dotted (sub-threshold)
NAT = {(0, 1): 4.0, (1, 2): 3.5, (2, 3): 2.5, (3, 4): 2.5, (2, 4): 3.0, (4, "Ta"): 4.0,
       (0, 5): 3.0, (5, 10): 3.0, (10, 11): 4.0, (11, 12): 3.0, (12, 9): 3.0,
       (9, 4): 3.0, (9, "Tb"): 3.0,
       (0, 6): 1.0, (5, 6): 1.0, (6, 2): 1.2, (8, 11): 1.0, (5, 8): 1.0}
DOT = [(6, 8), (8, 7), (7, 2), (7, 9)]

# residual: S3.1-like path strengthened, far paths weakened; topology unchanged
UP = {(6, 2): 4.0, (2, 4): 4.5, (4, "Ta"): 5.5, (5, 6): 2.0}
DOWN = {(10, 11): 2.4, (11, 12): 1.8, (12, 9): 1.8, (9, "Tb"): 1.8}
TRANS = [(6, 2), (6, 8), (5, 6), (8, 11), (5, 8), (0, 6)]  # opened while pressurised


def edge(ax, a, b, w, col, ls="-", alpha=1, z=2):
    (x0, y0), (x1, y1) = N[a], N[b]
    ax.plot([x0, x1], [y0, y1], color=col, lw=w, ls=ls, alpha=alpha,
            solid_capstyle="round", zorder=z)


def base(ax, title, cap):
    ax.set_xlim(0, 10); ax.set_ylim(-0.3, 10.6); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, loc="left", fontsize=9, fontweight="bold")
    ax.add_patch(Rectangle((9.35, 0.5), 0.45, 9.0, color="#d6d6d6", lw=0, zorder=1))
    ax.text(9.57, 9.75, "tunnel", ha="center", fontsize=6.5, color=SOFT)
    for k in BH:
        x, y = N[k]
        ax.plot([x, x], [y, 10.4], color="#9a9a9a", lw=1.3, zorder=1)
    ax.text(0.0, -0.9, cap, fontsize=6.8, color=SOFT, va="top", transform=ax.transData)


def nodes(ax, ring=()):
    for k, (x, y) in N.items():
        if isinstance(k, str):
            continue
        big = k in BH
        ax.add_patch(Circle((x, y), 0.38 if big else 0.22, fc="white",
                            ec="#222222", lw=1.6 if big else 0.9, zorder=6))
    for k in ring:
        ax.add_patch(Circle(N[k], 0.72, fc="none", ec=GREEN, lw=2.0, zorder=7))


def natural_net(ax, mod=None, fade=1.0):
    for e, w in NAT.items():
        col = DARK
        if mod:
            if e in UP:
                w = UP[e]
            elif e in DOWN:
                w, col = DOWN[e], WEAK
        edge(ax, *e, w, col, alpha=fade)
    for e in DOT:
        edge(ax, *e, 0.9, DARK, ls=(0, (1.5, 1.5)), alpha=fade)


fig, axs = plt.subplots(1, 4, figsize=(11, 3.6))
plt.subplots_adjust(left=0.02, right=0.99, top=0.88, bottom=0.24, wspace=0.08)

# a natural
ax = axs[0]
base(ax, "a. natural", "flow on a backbone near the\npercolation threshold;\nboreholes on weak links")
natural_net(ax); nodes(ax)

# b during stimulation
ax = axs[1]
base(ax, "b. during stimulation", "pressurised patches: weak links\nopen transiently (above k$_c$);\nseismicity in the halo")
for k, r in ((6, 2.4), (8, 2.6)):
    ax.add_patch(Circle(N[k], r, fc="#cfe0f5", ec="none", alpha=0.6, zorder=0))
natural_net(ax)
for e in TRANS:
    edge(ax, *e, 4.0, LIGHT, z=3)
rng = np.random.default_rng(3)
for k, r in ((6, 2.1), (8, 2.3)):
    th = rng.uniform(0, 2 * np.pi, 22); rr = r * np.sqrt(rng.uniform(0.1, 1, 22))
    ax.scatter(N[k][0] + rr * np.cos(th), N[k][1] + rr * np.sin(th), s=5,
               color=PURPLE, alpha=0.8, zorder=4, lw=0)
nodes(ax)

# c residual
ax = axs[2]
base(ax, "c. residual (post-stimulation)", "same topology, no new links;\nexisting paths strengthened, flow\nrerouted to tunnel, far paths lose")
natural_net(ax, mod=True); nodes(ax, ring=(6,))
ax.text(4.75, 6.05, "S3.1", color=DARK, fontsize=7, fontweight="bold", rotation=39)
ax.add_patch(FancyArrowPatch((7.0, 7.4), (9.1, 6.9), connectionstyle="arc3,rad=-0.2",
                             arrowstyle="-|>", mutation_scale=9, color=DARK, lw=1.0, zorder=8))
ax.text(5.3, 0.15, "−", color=WEAK, fontsize=13, fontweight="bold")
ax.text(5.6, 8.55, "+", color=DARK, fontsize=12, fontweight="bold")
ax.add_patch(Circle(N[7], 0.6, fc="none", ec=ORANGE, lw=1.3, ls=(0, (2, 1.5)), zorder=7))
ax.text(N[7][0] + 0.7, N[7][1] - 0.2, "?", color=ORANGE, fontsize=11)

# d long term
ax = axs[3]
base(ax, "d. long term", "persistent, or partial\nhealing / sealing? (untested)")
natural_net(ax, mod=True, fade=0.6); nodes(ax, ring=(6,))
ax.text(7.9, 10.5, "?", color="#999999", fontsize=20, ha="center", va="top")

fig.text(0.02, 0.02, "Schematic. Line width ~ log T; dotted = below conductive threshold. "
         "Residual pattern after INV1 (S3.1 +0.4 log T, 14/14 networks), PERC1 (no new "
         "network-scale connectivity) and the field ΔlogD–D0 trend (redistribution).",
         fontsize=6.3, color=SOFT)
for e in ("png", "pdf", "svg"):
    fig.savefig(f"{OUT}/concept_stages_v2_1.{e}", dpi=300)
print("ok")
