"""Sketch: time evolution of a fault-zone fracture network (2D DFN snapshots) and of local vs network permeability."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Circle
INK, INK2 = "#222222", "#777777"; FC, TEAL, RED, PURP, BLUE, ORNG = "#34507f", "#1b9e77", "#d95f02", "#7b5ea7", "#1f5fc9", "#d98c1f"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
def sk(arts, s=0.35):
    for a in (arts if isinstance(arts, list) else [arts]): a.set_sketch_params(s, 40, 1.2)
    return arts
rng = np.random.default_rng(7)
# ---- fracture network ---------------------------------------------------------
F = []                                                   # (x1, y1, x2, y2, aperture_class 0..1)
for y, x0, L, ap in ((4.1, 0.2, 5.5, 0.95), (3.5, 3.6, 6.0, 0.55), (2.9, 0.4, 4.2, 0.35), (2.55, 5.1, 4.6, 0.85), (1.95, 0.8, 5.2, 0.3),
                     (1.3, 3.9, 5.8, 0.6), (0.7, 0.2, 6.0, 0.9), (3.15, 6.2, 3.4, 0.25)):
    a = np.radians(-6 + rng.normal(0, 2)); F.append([x0, y, x0 + L*np.cos(a), y + L*np.sin(a), ap])
for i in range(22):
    x, y = rng.uniform(0.5, 9.5), rng.uniform(0.5, 4.3); a = np.radians(rng.choice([58, -62]) + rng.normal(0, 6)); L = rng.uniform(0.7, 1.6)
    F.append([x - L/2*np.cos(a), y - L/2*np.sin(a), x + L/2*np.cos(a), y + L/2*np.sin(a), rng.uniform(0.05, 0.45)])
F = np.array(F)
BH = {"INJ1": 3.0, "INJ2": 5.2, "PRP": 7.9}
def hit(xb, ytarget):
    best = None
    for i, (x1, y1, x2, y2, ap) in enumerate(F[:8]):
        if min(x1, x2) < xb < max(x1, x2):
            y = y1 + (y2 - y1)*(xb - x1)/(x2 - x1)
            if best is None or abs(y - ytarget) < abs(best[1] - ytarget): best = (i, y)
    return best
I1, I2, OB = hit(BH["INJ1"], 2.0), hit(BH["INJ2"], 1.3), hit(BH["PRP"], 2.5)
INJ = [(BH["INJ1"], I1[1], I1[0]), (BH["INJ2"], I2[1], I2[0])]
for _, _, i in INJ: F[i, 4] = 0.42
INJF = {i for _, _, i in INJ}
lw_of = lambda ap: 0.5 + 3.2*ap
def pinch(ax, xc, yc, i, col, lw, ls="-"):
    x1, y1, x2, y2, _ = F[i]; d = np.array([x2 - x1, y2 - y1]); d /= np.linalg.norm(d); h = 0.45
    ax.plot([xc - h*d[0], xc + h*d[0]], [yc - h*d[1], yc + h*d[1]], c="white", lw=lw_of(F[i, 4]) + 1.6, solid_capstyle="butt", zorder=3)
    sk(ax.plot([xc - h*d[0], xc + h*d[0]], [yc - h*d[1], yc + h*d[1]], c=col, lw=lw, ls=ls, solid_capstyle="butt", zorder=3.1))
def in_halo(f, xc, yc, rx=1.7, ry=0.9):
    t = np.linspace(0, 1, 20); px = f[0] + (f[2] - f[0])*t; py = f[1] + (f[3] - f[1])*t
    return np.any(((px - xc)/rx)**2 + ((py - yc)/ry)**2 < 1)
def draw(ax, stage):
    ax.add_patch(plt.Rectangle((0, 0.25), 10, 4.3, fc="#f6f3ee", ec="none", zorder=0))     # fault zone
    for i, f in enumerate(F):
        lw, col, al = lw_of(f[4]), FC, 1.0
        if stage == "stim" and any(in_halo(f, x, y) for x, y, _ in INJ): lw = max(lw, 2.4) + 1.2; col = "#5b86c9"
        if stage in ("resid", "long") and i in INJF: lw += 1.3 if stage == "resid" else 0.9
        if stage == "long": al = 0.8
        sk(ax.plot([f[0], f[2]], [f[1], f[3]], c=col, lw=lw, alpha=al, solid_capstyle="round", zorder=2))
    if stage == "stim":
        for x, y, _ in INJ:
            ax.add_patch(Ellipse((x, y), 3.4, 1.8, angle=-6, fc="#cfe0f6", ec="none", alpha=0.6, zorder=1))
        pts = []
        for f in F:
            if any(in_halo(f, x, y) for x, y, _ in INJ):
                for t in rng.uniform(0, 1, 5):
                    px, py = f[0] + (f[2] - f[0])*t, f[1] + (f[3] - f[1])*t
                    if any(((px - x)/1.7)**2 + ((py - y)/0.9)**2 < 1 for x, y, _ in INJ): pts.append((px, py))
        pts = np.array(pts); ax.scatter(pts[:, 0], pts[:, 1], s=11, c="#4a1463", edgecolor="white", lw=0.3, alpha=0.95, zorder=4)
    # near-wellbore constrictions at injection points
    for x, y, i in INJ:
        if stage == "nat": pinch(ax, x, y, i, FC, 0.45)
    # new tensile (mode I) wing linking injection fracture to neighbour, and a local closure at the monitoring interval
    if stage in ("resid", "long"):
        for (x0, y0, x1, y1) in ((BH["INJ1"] + 0.25, I1[1] - 0.02, BH["INJ1"] + 0.55, I1[1] + 0.62), (BH["INJ2"] - 0.2, I2[1] + 0.05, BH["INJ2"] - 0.45, I2[1] + 0.6)):
            sk(ax.plot([x0, x1], [y0, y1], c=TEAL, lw=1.8 if stage == "resid" else 1.2, solid_capstyle="round", zorder=3.2))
        pinch(ax, BH["PRP"], OB[1], OB[0], RED, 0.6, ls=(0, (1.5, 1)))
    for name, xb in BH.items():
        ax.plot([xb, xb + 0.15], [4.95, -0.05], c="0.45", lw=1.4, zorder=5)
        ax.text(xb + 0.18, 4.92, name, fontsize=5.6, color=INK2, va="top")
    for x, y, _ in INJ:
        ec = TEAL if stage in ("resid", "long") else INK
        ax.add_patch(Circle((x + 0.15*(4.95 - y)/5.0, y), 0.16, fc="white", ec=ec, lw=1.4, zorder=6))
    ax.add_patch(Circle((BH["PRP"] + 0.15*(4.95 - OB[1])/5.0, OB[1]), 0.12, fc="white", ec=RED if stage in ("resid", "long") else "#555555", lw=1.1, zorder=6))
    ax.set_xlim(0, 10); ax.set_ylim(-0.1, 5.0); ax.set_aspect("equal"); ax.axis("off")
fig = plt.figure(figsize=(7.4, 5.2), layout="constrained")
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.05])
TIT = [("natural", "near-wellbore constrictions (pinched);\nflow channelised along a few wide fractures"),
       ("during stimulation", "pressurised patch: fractures open,\nseismicity on reactivated fractures"),
       ("residual (post-seismic)", "constrictions removed, tensile wings link\nneighbours (teal); local closure bypassed (orange)"),
       ("long term", "persistent, or partial healing / sealing?")]
for k, st in enumerate(("nat", "stim", "resid", "long")):
    a = fig.add_subplot(gs[k//2, k % 2]); draw(a, st)
    a.set_title(f"{'abcd'[k]}. {TIT[k][0]}", fontsize=7.8, loc="left", fontweight="bold")
    a.text(0.0, -0.01, TIT[k][1], transform=a.transAxes, fontsize=6.2, color=INK2, va="top")
    if st == "long": a.text(9.5, 4.6, "?", fontsize=15, color="0.6", ha="center", va="center", zorder=7)
# ---- timeline ------------------------------------------------------------------
t = fig.add_subplot(gs[2, :]); x = np.linspace(0, 10, 1500); s = lambda x, x0, w: 1/(1 + np.exp(-(x - x0)/w)); inj0, inj1 = 2.0, 3.6
def series(k0, kinj, k1, heal=0.0):
    y = k0 + (kinj - k0)*s(x, inj0 + 0.15, 0.06); m = x >= inj1; y[m] = k1 + (kinj - k1)*np.exp(-(x[m] - inj1)/0.35)
    return y - (k1 - k0)*heal*(1 - np.exp(-np.clip(x - 7.4, 0, None)/1.2))*(x > 7.4)
m0 = x <= 7.4; m1 = x >= 7.4
sk(t.plot(x[m0], series(1.0, 6.2, 4.0)[m0], c=BLUE, lw=2.0, label="local permeability (pulse test, injection interval)"))
sk(t.plot(x[m0], series(3.9, 5.0, 4.3)[m0], c=ORNG, lw=2.0, label="effective permeability (cross-hole, network)"))
for heal, ls in ((0, (0, (5, 3))), (0.6, (0, (1, 2)))):
    sk(t.plot(x[m1], series(1.0, 6.2, 4.0, heal)[m1], c=BLUE, lw=1.3, ls=ls)); sk(t.plot(x[m1], series(3.9, 5.0, 4.3, heal*0.5)[m1], c=ORNG, lw=1.3, ls=ls))
t.axvspan(inj0, inj1, color="#eef3fb", lw=0, zorder=0)
t.annotate("", xy=(1.2, 3.85), xytext=(1.2, 1.05), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.9)); t.text(1.32, 2.45, "large gap:\nlocal ≪ network", fontsize=6.5, va="center")
t.text(6.0, 3.55, "gap closed", fontsize=6.5); t.text(4.1, 2.9, "local gain ≫ network gain", fontsize=6.5)
for lab, xm in zip("abcd", (1.0, 2.9, 5.6, 8.8)):
    t.text(xm, 6.85, lab, ha="center", va="center", fontsize=7.5, fontweight="bold", bbox=dict(boxstyle="circle,pad=0.18", fc="white", ec=INK, lw=0.8))
    t.plot([xm, xm], [0.3, 6.55], c="0.85", lw=0.7, ls=(0, (2, 2)), zorder=0)
r = np.where(x < inj1, s(x, inj0 + 0.2, 0.06), np.exp(-(x - inj1)/0.25))*(1 + 0.25*np.sin(22*x)*(x < inj1))
sk(t.fill_between(x, 0, 0.55*r, color=PURP, alpha=0.6, lw=0)); t.text(inj1 + 0.9, 0.2, "seismicity", fontsize=6.5, color=PURP)
t.set_xlim(0, 10); t.set_ylim(0, 7.3); t.set_xticks([]); t.set_yticks([]); t.set_ylabel("permeability (log)"); t.set_xlabel("time (not to scale)")
t.annotate("", xy=(0, 7.3), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=0.9), annotation_clip=False)
t.annotate("", xy=(10, 0), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=0.9), annotation_clip=False)
for sp in t.spines.values(): sp.set_visible(False)
t.legend(loc="lower right", fontsize=6.4, frameon=False, bbox_to_anchor=(1.0, 0.04))
fig.savefig("figS_concept_dfn_evolution.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_concept_dfn_evolution.pdf", bbox_inches="tight")
