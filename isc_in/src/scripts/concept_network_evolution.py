"""Sketch: time evolution of a fault-zone flow network (snapshots) and of local vs network-scale permeability."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Circle
INK, INK2 = "#222222", "#777777"; BLUE, ORNG, TEAL, RED, PURP = "#1f5fc9", "#d98c1f", "#1b9e77", "#d95f02", "#7b5ea7"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
def sk(arts):
    for a in (arts if isinstance(arts, list) else [arts]): a.set_sketch_params(0.5, 60, 1.4)
    return arts
# --- network geometry (fixed) ------------------------------------------------
N = {"I1": (2.0, 3.0), "I2": (2.6, 1.3), "a": (0.6, 3.6), "b": (1.0, 2.0), "c": (3.6, 3.7), "d": (4.2, 2.4), "e": (3.4, 0.4),
     "f": (0.9, 0.6), "g": (5.2, 3.3), "h": (5.4, 1.2), "k": (1.6, 4.4), "m": (4.6, 4.4)}
# edges: (n1, n2, class) class: B backbone, M medium, W weak (sub-threshold), S near-wellbore constriction
E = [("a", "k", "B"), ("k", "c", "B"), ("c", "g", "B"), ("g", "h", "B"), ("c", "m", "M"), ("a", "b", "M"), ("b", "f", "M"), ("f", "e", "B"), ("e", "h", "B"),
     ("b", "I1", "S"), ("I1", "c", "S"), ("I2", "e", "S"), ("I2", "b", "S"), ("I1", "I2", "W"), ("I2", "d", "W"), ("d", "g", "M"), ("d", "h", "W"), ("d", "c", "W"), ("m", "g", "M")]
W0 = {"B": 3.2, "M": 1.6, "W": 0.45, "S": 0.5}
INJ = ("I1", "I2"); CLOSED = "d"
def draw_net(ax, stage):
    for n1, n2, c in E:
        (x1, y1), (x2, y2) = N[n1], N[n2]; w = W0[c]; ls = "-"; col = "#3b5a8c"; alpha = 1.0
        near = n1 in INJ or n2 in INJ
        if stage == "stim":
            if near: w = 3.6; col = "#5b86c9"
            elif c == "W": w = 1.4
        if stage in ("resid", "long"):
            if c == "S": w = 2.4                                   # constriction removed
            if c == "W" and near: w = 1.5                          # new marginal link through opened node
            if c == "W" and CLOSED in (n1, n2) and not near: w = 0.35  # local closure on one strand
            if stage == "long":
                if c in ("S",): w = 1.6
                if c == "W" and near: w = 0.9
                alpha = 0.85
        if c == "W" and w < 0.6: ls = (0, (2, 2))
        sk(ax.plot([x1, x2], [y1, y2], c=col, lw=w, ls=ls, solid_capstyle="round", alpha=alpha, zorder=2))
    for n, (x, y) in N.items():
        if n in INJ:
            ax.plot([x, x], [y + 0.05, 5.0], c="0.55", lw=1.2, zorder=1)          # borehole
            ax.add_patch(Circle((x, y), 0.17, fc="white", ec=INK, lw=1.2, zorder=4))
        else:
            ax.add_patch(Circle((x, y), 0.11, fc="white", ec="#555555", lw=0.8, zorder=4))
    if stage == "stim":
        for n in INJ:
            x, y = N[n]; ax.add_patch(Circle((x, y), 1.25, fc="#cfe0f6", ec="none", alpha=0.55, zorder=0))
        rng = np.random.default_rng(1)
        for n, cnt in (("I1", 26), ("I2", 14)):
            x, y = N[n]; r = 1.15*np.sqrt(rng.uniform(0, 1, cnt)); t = rng.uniform(0, 2*np.pi, cnt)
            ax.scatter(x + r*np.cos(t), y + r*np.sin(t), s=6, c=PURP, alpha=0.8, lw=0, zorder=3)
    if stage in ("resid", "long"):
        for n in INJ:
            x, y = N[n]; ax.add_patch(Circle((x, y), 0.3, fc="none", ec=TEAL, lw=1.6, zorder=5))
        x, y = N[CLOSED]; ax.add_patch(Circle((x, y), 0.26, fc="none", ec=RED, lw=1.4, ls=(0, (2, 1.2)), zorder=5))
    ax.set_xlim(0.1, 5.9); ax.set_ylim(-0.1, 5.0); ax.set_aspect("equal"); ax.axis("off")
fig = plt.figure(figsize=(7.3, 4.6), layout="constrained")
gs = fig.add_gridspec(2, 4, height_ratios=[1.25, 1.0])
TIT = [("natural", "constrictions at the boreholes;\nflow channelised on a backbone"),
       ("during stimulation", "pressurised patches open;\nseismicity in the halo"),
       ("residual (post-seismic)", "constrictions removed, new links;\nlocal closure bypassed"),
       ("long term", "persistent, or partial\nhealing / sealing?")]
for i, (st, (t, sub)) in enumerate(zip(("nat", "stim", "resid", "long"), TIT)):
    a = fig.add_subplot(gs[0, i]); draw_net(a, st)
    a.set_title(f"{'abcd'[i]}. {t}", fontsize=7.8, loc="left", fontweight="bold")
    a.text(0.0, -0.06, sub, transform=a.transAxes, fontsize=6.3, color=INK2, va="top")
    if st == "long": a.text(5.2, 4.5, "?", fontsize=16, color="0.6", ha="center", va="center")
# --- timeline ---------------------------------------------------------------
t = fig.add_subplot(gs[1, :])
x = np.linspace(0, 10, 1500); s = lambda x, x0, w: 1/(1 + np.exp(-(x - x0)/w))
inj0, inj1 = 2.0, 3.6
def series(k0, kinj, k1, heal=0.0):
    y = k0 + (kinj - k0)*s(x, inj0 + 0.15, 0.06)
    m = x >= inj1; y[m] = k1 + (kinj - k1)*np.exp(-(x[m] - inj1)/0.35)
    y = y - (k1 - k0)*heal*(1 - np.exp(-np.clip(x - 7.4, 0, None)/1.2))*(x > 7.4)
    return y
loc = series(1.0, 6.2, 4.0); net = series(3.9, 5.0, 4.3)
sk(t.plot(x[x <= 7.4], loc[x <= 7.4], c=BLUE, lw=2.0, label="local permeability (pulse test, injection interval)"))
sk(t.plot(x[x <= 7.4], net[x <= 7.4], c=ORNG, lw=2.0, label="effective permeability (cross-hole, network backbone)"))
m = x >= 7.4
for heal, ls in ((0, (0, (5, 3))), (0.6, (0, (1, 2)))):
    sk(t.plot(x[m], series(1.0, 6.2, 4.0, heal)[m], c=BLUE, lw=1.3, ls=ls)); sk(t.plot(x[m], series(3.9, 5.0, 4.3, heal*0.5)[m], c=ORNG, lw=1.3, ls=ls))
t.axvspan(inj0, inj1, color="#eef3fb", lw=0, zorder=0)
# gap arrows
for xg, y0, y1, txt in ((1.2, 1.05, 3.85, "large gap:\nlocal ≪ network"), (6.3, 4.05, 4.25, "gap closed")):
    t.annotate("", xy=(xg, y1), xytext=(xg, y0), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.9))
    t.text(xg + 0.12, (y0 + y1)/2 + (0 if xg < 5 else -0.55), txt, fontsize=6.5, color=INK, va="center")
t.text(4.1, 2.9, "local gain ≫ network gain", fontsize=6.5, color=INK)
# snapshot markers
for lab, xm in zip("abcd", (1.0, 2.9, 5.6, 8.8)):
    t.text(xm, 6.85, lab, ha="center", va="center", fontsize=7.5, fontweight="bold", color=INK,
           bbox=dict(boxstyle="circle,pad=0.18", fc="white", ec=INK, lw=0.8))
    t.plot([xm, xm], [0.3, 6.55], c="0.85", lw=0.7, ls=(0, (2, 2)), zorder=0)
# seismicity band
r = np.where(x < inj1, s(x, inj0 + 0.2, 0.06), np.exp(-(x - inj1)/0.25))*(1 + 0.25*np.sin(22*x)*(x < inj1))
sk(t.fill_between(x, 0, 0.55*r, color=PURP, alpha=0.6, lw=0))
t.text(inj1 + 0.9, 0.2, "seismicity", fontsize=6.5, color=PURP)
t.set_xlim(0, 10); t.set_ylim(0, 7.3); t.set_xticks([]); t.set_yticks([])
t.set_ylabel("permeability (log)"); t.set_xlabel("time (not to scale)")
t.annotate("", xy=(0, 7.3), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=0.9), annotation_clip=False)
t.annotate("", xy=(10, 0), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=0.9), annotation_clip=False)
for sp in t.spines.values(): sp.set_visible(False)
t.legend(loc="lower right", fontsize=6.4, frameon=False, bbox_to_anchor=(1.0, 0.04))
fig.savefig("figS_concept_network_evolution.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_concept_network_evolution.pdf", bbox_inches="tight")
