"""Sketch: time evolution of flow structure in a fault zone (Faulkner et al. 2010-style architecture: core + damage zone + host),
no boreholes; plus timeline of local vs network-scale permeability."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Polygon
INK, INK2 = "#222222", "#777777"; FC, TEAL, RED, PURP, BLUE, ORNG = "#34507f", "#1b9e77", "#d95f02", "#7b5ea7", "#1f5fc9", "#d98c1f"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
def sk(arts, s=0.35):
    for a in (arts if isinstance(arts, list) else [arts]): a.set_sketch_params(s, 40, 1.2)
    return arts
rng = np.random.default_rng(11)
X0, X1, YC, CORE, DZ = 0.0, 10.0, 2.5, 0.16, 1.55            # core half-width, damage-zone half-width
core_y = lambda x: YC + 0.12*np.sin(0.7*x) - 0.03*x          # slightly undulating core
# ---- fractures --------------------------------------------------------------------
F = []
def add(x, y, ang, L, ap): a = np.radians(ang); F.append([x - L/2*np.cos(a), y - L/2*np.sin(a), x + L/2*np.cos(a), y + L/2*np.sin(a), ap])
# principal slip surfaces bounding the core (backbone)
for dy, ap in ((CORE + 0.08, 0.95), (-(CORE + 0.08), 0.85)):
    xs = np.linspace(X0 + 0.1, X1 - 0.1, 9)
    for xa, xb in zip(xs[:-1], xs[1:]): F.append([xa, core_y(xa) + dy, xb, core_y(xb) + dy, ap])
# damage-zone fractures: density decays away from the core
n = 0
while n < 68:
    x, d = rng.uniform(X0 + 0.2, X1 - 0.2), rng.uniform(CORE + 0.2, 2.35)
    if rng.uniform() > np.exp(-(d - CORE)/0.75): continue
    side = rng.choice([-1, 1]); y = core_y(x) + side*d
    if not (0.15 < y < 4.85): continue
    kind = rng.uniform()
    ang = rng.normal(-4, 6) if kind < 0.35 else (rng.normal(55, 8)*side if kind < 0.75 else rng.normal(-60, 8)*side)
    L = rng.uniform(0.6, 1.6) if kind >= 0.35 else rng.uniform(1.2, 2.8)
    ap = np.clip(rng.lognormal(np.log(0.22), 0.5)*np.exp(-(d - CORE)/2.0), 0.05, 0.7)
    add(x, y, ang, L, ap); n += 1
# injection fractures (explicit) and a mid-field fracture that closes
INJ = [(3.0, core_y(3.0) + 0.75), (6.3, core_y(6.3) - 0.65)]
INJF = []
for (x, y), ang in zip(INJ, (-8, 4)):
    add(x, y, ang, 2.4, 0.38); INJF.append(len(F))  # noqa
INJF = [len(F) - 2, len(F) - 1]
OBS = (8.3, core_y(8.3) + 0.6); add(OBS[0], OBS[1], -5, 2.0, 0.55); OBSF = len(F) - 1
F = np.array(F)
lw_of = lambda ap: 0.4 + 3.2*ap
def pinch(ax, xc, yc, i, col, lw, ls="-", h=0.42):
    x1, y1, x2, y2, _ = F[i]; d = np.array([x2 - x1, y2 - y1]); d /= np.linalg.norm(d)
    ax.plot([xc - h*d[0], xc + h*d[0]], [yc - h*d[1], yc + h*d[1]], c=BG_DZ, lw=lw_of(F[i, 4]) + 1.8, solid_capstyle="butt", zorder=3)
    sk(ax.plot([xc - h*d[0], xc + h*d[0]], [yc - h*d[1], yc + h*d[1]], c=col, lw=lw, ls=ls, solid_capstyle="butt", zorder=3.1))
def in_halo(f, xc, yc, rx=1.25, ry=0.6):
    t = np.linspace(0, 1, 20); px = f[0] + (f[2] - f[0])*t; py = f[1] + (f[3] - f[1])*t
    return np.any(((px - xc)/rx)**2 + ((py - yc)/ry)**2 < 1)
BG_HOST, BG_DZ, BG_CORE = "#f7f5f1", "#efe9df", "#b9ada0"
def draw(ax, stage, labels=False):
    xx = np.linspace(X0, X1, 200)
    ax.add_patch(plt.Rectangle((X0, 0), X1 - X0, 5, fc=BG_HOST, ec="none", zorder=0))
    ax.add_patch(Polygon(np.r_[np.c_[xx, core_y(xx) + DZ], np.c_[xx[::-1], core_y(xx[::-1]) - DZ]], fc=BG_DZ, ec="none", zorder=0.2))
    ax.add_patch(Polygon(np.r_[np.c_[xx, core_y(xx) + CORE], np.c_[xx[::-1], core_y(xx[::-1]) - CORE]], fc=BG_CORE, ec="none", hatch="...", zorder=0.4))
    for i, f in enumerate(F):
        lw, col, al = lw_of(f[4]), FC, 1.0
        if stage == "stim" and any(in_halo(f, x, y) for x, y in INJ): lw = max(lw, 1.6) + 0.9; col = "#5b86c9"
        if stage in ("resid", "long") and i in INJF: lw += 1.3 if stage == "resid" else 0.9
        if stage == "long": al = 0.8
        sk(ax.plot([f[0], f[2]], [f[1], f[3]], c=col, lw=lw, alpha=al, solid_capstyle="round", zorder=2))
    if stage == "stim":
        for x, y in INJ: ax.add_patch(Ellipse((x, y), 2.6, 1.25, angle=-4, fc="#cfe0f6", ec="none", alpha=0.6, zorder=1))
        pts = []
        for f in F:
            if any(in_halo(f, x, y) for x, y in INJ):
                for t in rng.uniform(0, 1, 2):
                    px, py = f[0] + (f[2] - f[0])*t, f[1] + (f[3] - f[1])*t
                    if any(((px - x)/1.25)**2 + ((py - y)/0.6)**2 < 1 for x, y in INJ): pts.append((px, py))
        pts = np.array(pts); ax.scatter(pts[:, 0], pts[:, 1], s=9, c="#4a1463", edgecolor="white", lw=0.3, zorder=4)
    for (x, y), i in zip(INJ, INJF):
        if stage == "nat":
            pinch(ax, x, y, i, FC, 0.35, h=0.55)
            ax.annotate("constriction", (x + 0.35, y - 0.05), xytext=(x + 0.9, y + (0.75 if y > YC else -0.8)), fontsize=5.8, color=INK2,
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6), zorder=7)
    if stage in ("resid", "long"):
        for (x, y), sgn in zip(INJ, (1, -1)):
            sk(ax.plot([x + 0.3, x + 0.62], [y + 0.0, y + 0.6*sgn], c=TEAL, lw=1.8 if stage == "resid" else 1.2, solid_capstyle="round", zorder=3.2))
            sk(ax.plot([x - 0.45, x - 0.75], [y, y - 0.5*sgn], c=TEAL, lw=1.8 if stage == "resid" else 1.2, solid_capstyle="round", zorder=3.2))
        pinch(ax, OBS[0], OBS[1], OBSF, RED, 0.6, ls=(0, (1.5, 1)))
    # injection points and observation point (no boreholes)
    for x, y in INJ:
        ec = TEAL if stage in ("resid", "long") else INK
        ax.scatter(x, y, s=60, marker="v", c="white", edgecolor=ec, lw=1.3, zorder=6)
    ax.scatter(OBS[0], OBS[1], s=28, marker="o", c="white", edgecolor=RED if stage in ("resid", "long") else "#555555", lw=1.1, zorder=6)
    if labels:
        xr = X1 + 0.15
        for (y0, y1, txt) in ((core_y(X1) + DZ, 4.95, "host rock"), (core_y(X1) + CORE, core_y(X1) + DZ, "damage\nzone"),
                              (core_y(X1) - CORE, core_y(X1) + CORE, "core"), (core_y(X1) - DZ, core_y(X1) - CORE, "damage\nzone"), (0.05, core_y(X1) - DZ, "host rock")):
            ax.plot([xr, xr], [y0 + 0.04, y1 - 0.04], c=INK2, lw=0.8, clip_on=False); ax.text(xr + 0.12, (y0 + y1)/2, txt, fontsize=5.8, color=INK2, va="center", clip_on=False)
    ax.set_xlim(X0, X1 + (1.4 if labels else 0)); ax.set_ylim(0, 5.0); ax.set_aspect("equal"); ax.axis("off")
fig = plt.figure(figsize=(7.4, 5.3), layout="constrained")
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.05])
TIT = [("natural", "near-injection constrictions (pinched); flow channelised along\nslip surfaces bounding the low-k core and wide damage-zone fractures"),
       ("during stimulation", "pressurised patches in the damage zone: fractures open,\nseismicity on reactivated fractures"),
       ("residual (post-seismic)", "constrictions removed, tensile wings link neighbours (teal);\nlocal closure bypassed through the damage-zone network (orange)"),
       ("long term", "persistent, or partial healing / sealing?")]
for k, st in enumerate(("nat", "stim", "resid", "long")):
    a = fig.add_subplot(gs[k//2, k % 2]); draw(a, st, labels=(k % 2 == 1))
    a.set_title(f"{'abcd'[k]}. {TIT[k][0]}", fontsize=7.8, loc="left", fontweight="bold")
    a.text(0.0, -0.01, TIT[k][1], transform=a.transAxes, fontsize=6.0, color=INK2, va="top")
    if st == "long": a.text(9.4, 4.55, "?", fontsize=15, color="0.6", ha="center", va="center", zorder=7)
from matplotlib.lines import Line2D as L2
fig.legend([L2([], [], ls="", marker="v", ms=6, mfc="white", mec=INK, mew=1.2), L2([], [], ls="", marker="o", ms=4.5, mfc="white", mec="#555555", mew=1)],
           ["injection point", "monitoring interval"], loc="outside upper right", ncol=2, fontsize=6.3, frameon=False)
# ---- timeline --------------------------------------------------------------------
t = fig.add_subplot(gs[2, :]); x = np.linspace(0, 10, 1500); s = lambda x, x0, w: 1/(1 + np.exp(-(x - x0)/w)); inj0, inj1 = 2.0, 3.6
def series(k0, kinj, k1, heal=0.0):
    y = k0 + (kinj - k0)*s(x, inj0 + 0.15, 0.06); m = x >= inj1; y[m] = k1 + (kinj - k1)*np.exp(-(x[m] - inj1)/0.35)
    return y - (k1 - k0)*heal*(1 - np.exp(-np.clip(x - 7.4, 0, None)/1.2))*(x > 7.4)
m0 = x <= 7.4; m1 = x >= 7.4
sk(t.plot(x[m0], series(1.0, 6.2, 4.0)[m0], c=BLUE, lw=2.0, label="local permeability (pulse test, injection interval)"))
sk(t.plot(x[m0], series(3.9, 5.0, 4.3)[m0], c=ORNG, lw=2.0, label="effective permeability (cross-hole, fault-zone network)"))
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
fig.savefig("figS_concept_fault_evolution.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_concept_fault_evolution.pdf", bbox_inches="tight")
