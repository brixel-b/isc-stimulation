"""Conceptual percolation figure: stimulation as an irreversible shift across the connectivity threshold.
a. connectivity (spanning-cluster strength) vs fraction of conductive fractures p, with trajectories for marginal links and backbone
b. effective permeability vs p
c-d. bond-percolation lattice before / after (same random field; aperture increment near injection points)."""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#777777"; BLUE, ORNG, TEAL, RED, GREY = "#1f5fc9", "#d98c1f", "#1b9e77", "#d95f02", "#c9c9c9"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
def sk(arts, s=0.4):
    for a in (arts if isinstance(arts, list) else [arts]): a.set_sketch_params(s, 50, 1.3)
    return arts
PC = 0.5
# ---------------- lattice ----------------
NX, NY = 16, 10
def bonds(seed):
    r = np.random.default_rng(seed)
    return {("h", i, j): r.uniform() for i in range(NX - 1) for j in range(NY)} | {("v", i, j): r.uniform() for i in range(NX) for j in range(NY - 1)}
def ends(b):
    k, i, j = b; return ((i, j), (i + 1, j)) if k == "h" else ((i, j), (i, j + 1))
INJ = [(5.0, 6.0), (10.0, 3.5)]; A, B = (0, 5), (NX - 1, 4); CLOSE = ("h", 12, 6)
def p_local(b, stage):
    (i1, j1), (i2, j2) = ends(b); xm, ym = (i1 + i2)/2, (j1 + j2)/2
    p = 0.47
    if stage == "after":
        p += max(0.30*np.exp(-((xm - x)**2 + (ym - y)**2)/(2*1.6**2)) for x, y in INJ)
    return p
def is_open(u, b, stage):
    if stage == "after" and b == CLOSE: return False
    return u[b] < p_local(b, stage)
def clusters(u, stage):
    par = {}
    def f(a):
        par.setdefault(a, a)
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    for b in u:
        if is_open(u, b, stage):
            a1, a2 = ends(b); par[f(a1)] = f(a2)
    return f
def connected(u, stage): f = clusters(u, stage); return f(A) == f(B)
seed = next(s for s in range(2000) if not connected(bonds(s), "before") and connected(bonds(s), "after")
            and (lambda u: (lambda f: f((12, 6)) == f(B) or f((13, 6)) == f(B))(clusters(u, "after")))(bonds(s)))
U = bonds(seed)
def draw_lattice(ax, stage, title):
    f = clusters(U, stage); span = f(A)
    for b in U:
        (x1, y1), (x2, y2) = ends(b)
        if is_open(U, b, stage):
            on = f((x1, y1)) == span and f(B) == span
            near = stage == "after" and U[b] >= 0.47
            col = BLUE if on else "#7d8fb0"; lw = 2.2 if on else 1.2
            if near and not on: col = TEAL
            if near and on: col = TEAL
            sk(ax.plot([x1, x2], [y1, y2], c=col, lw=lw, solid_capstyle="round", zorder=2))
        else:
            ax.plot([x1, x2], [y1, y2], c="#e6e6e6", lw=0.6, zorder=1)
    if stage == "after":
        (x1, y1), (x2, y2) = ends(CLOSE); ax.plot([x1, x2], [y1, y2], c=RED, lw=1.6, ls=(0, (1.5, 1.2)), zorder=3)
        for x, y in INJ: ax.add_patch(plt.Circle((x, y), 2.4, fc="#cfe0f6", ec="none", alpha=0.45, zorder=0))
    for x, y in INJ: ax.scatter(x, y, marker="v", s=55, c="white", edgecolor=INK, lw=1.2, zorder=5)
    for (x, y), lab in ((A, "A"), (B, "B")):
        ax.scatter(x, y, s=45, c="white", edgecolor=INK, lw=1.2, zorder=5); ax.text(x + (-0.6 if x == 0 else 0.6), y, lab, ha="center", va="center", fontsize=7.5, fontweight="bold")
    ok = connected(U, stage)
    ax.text(0.5, -0.08, ("A–B connected: spanning path" if ok else "A–B not connected: isolated clusters"), transform=ax.transAxes, ha="center", fontsize=6.8,
            color=BLUE if ok else INK2)
    ax.set_title(title, loc="left", fontsize=7.8, fontweight="bold"); ax.set_xlim(-1.2, NX + 0.2); ax.set_ylim(-0.8, NY - 0.2); ax.set_aspect("equal"); ax.axis("off")
# ---------------- figure ----------------
fig = plt.figure(figsize=(7.4, 5.4), layout="constrained"); gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1])
a = fig.add_subplot(gs[0, 0]); bx = fig.add_subplot(gs[0, 1])
p = np.linspace(0.3, 1.0, 400)
P = np.where(p > PC, ((p - PC)/(1 - PC))**0.2, 0.0)                     # spanning-cluster strength (schematic, beta ~ 5/36)
K = np.where(p > PC, ((p - PC)/(1 - PC))**1.3, np.nan)                   # effective conductivity (schematic, t ~ 1.3)
for ax_ in (a, bx): ax_.axvline(PC, c=INK2, lw=0.8, ls=(0, (3, 2))); ax_.axvspan(0.3, PC, color="#f3f3f3", lw=0, zorder=0)
sk(a.plot(p, P, c=INK, lw=1.8)); sk(bx.plot(p, np.log10(K), c=INK, lw=1.8))
a.text(PC - 0.01, 1.04, "threshold p$_c$", ha="right", fontsize=6.8, color=INK2); a.text(0.4, 0.5, "disconnected", ha="center", fontsize=7, color=INK2, rotation=90)
bx.text(0.4, -2.0, "no spanning\nflow path", ha="center", fontsize=7, color=INK2)
# trajectories: marginal links (blue) and backbone (orange)
TR = {"marginal links": (BLUE, [0.47, 0.76, 0.57, 0.52]), "backbone": (ORNG, [0.80, 0.90, 0.82, 0.81])}
Pf = lambda q: ((q - PC)/(1 - PC))**0.2 if q > PC else 0.0
Kf = lambda q: np.log10(((q - PC)/(1 - PC))**1.3) if q > PC else -3.4
for name, (col, (q0, q1, q2, q3)) in TR.items():
    for ax_, fn in ((a, Pf), (bx, Kf)):
        pts = [(q, fn(q)) for q in (q0, q1, q2)]
        ax_.annotate("", xy=pts[1], xytext=pts[0], arrowprops=dict(arrowstyle="->", color=col, lw=1.4, connectionstyle="arc3,rad=-0.2"), zorder=4)
        ax_.annotate("", xy=pts[2], xytext=pts[1], arrowprops=dict(arrowstyle="->", color=col, lw=1.4, ls="--", connectionstyle="arc3,rad=-0.35"), zorder=4)
        for (q, y), mk, fc in zip(pts, ("o", "v", "o"), ("white", "white", col)):
            ax_.scatter(q, y, marker=mk, s=40, c=fc, edgecolor=col, lw=1.4, zorder=5)
a.annotate("irreversible:\nnew connections persist", xy=(0.57, Pf(0.57)), xytext=(0.515, 0.97), fontsize=6.4, color=BLUE,
           arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6))

# ---- inset: three single-fracture histories ----
ins = a.inset_axes([0.53, 0.07, 0.45, 0.43])
tt = np.linspace(0, 10, 600); sg = lambda x, x0, w: 1/(1 + np.exp(-(x - x0)/w)); T0, T1 = 2.5, 4.5
def hist(b0, binj, b1):
    y = b0 + (binj - b0)*sg(tt, T0, 0.08); m = tt >= T1; y[m] = b1 + (binj - b1)*np.exp(-(tt[m] - T1)/0.5); return y
BC = 1.0
ins.axvspan(T0 - 0.1, T1, color="#eef3fb", lw=0)
ins.axhline(BC, c=INK, lw=0.8, ls=(0, (3, 2)))
for (b0, bi, b1), col, lab, yl in (((0.25, 1.9, 0.55), "0.55", "stays below b$_c$", 0.42), ((0.7, 2.3, 1.35), TEAL, "crosses b$_c$, stays above", 1.58),
                                    ((1.9, 2.75, 2.05), ORNG, "already above b$_c$", 2.2)):
    sk(ins.plot(tt, hist(b0, bi, b1), c=col, lw=1.5))
    ins.text(9.9, yl, lab, ha="right", va="bottom" if yl > 1 else "top", fontsize=5.1, color=col if col != "0.55" else INK2, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.4))
ins.text(0.2, BC + 0.06, "b$_c$", fontsize=5.6, color=INK)
ins.text((T0 + T1)/2, 3.05, "injection", ha="center", fontsize=5.2, color=INK2)
ins.set_xlim(0, 10); ins.set_ylim(0, 3.3); ins.set_xticks([]); ins.set_yticks([])
ins.set_xlabel("time", fontsize=5.8, labelpad=1); ins.set_ylabel("aperture", fontsize=5.8, labelpad=1)
for sp in ("top", "right"): ins.spines[sp].set_visible(False)
for sp in ("left", "bottom"): ins.spines[sp].set_linewidth(0.6)
ins.patch.set_alpha(0.0)
a.text(0.86, 1.0, "backbone: far above p$_c$,\nsmall change", fontsize=6.4, color=ORNG, ha="center")
a.set_xlim(0.3, 1.0); a.set_ylim(-0.05, 1.12); a.set_xticks([]); a.set_yticks([])
a.set_xlabel("fraction of fractures above the\nconductive aperture threshold, p"); a.set_ylabel("connectivity\n(spanning-cluster strength)")
bx.set_xlim(0.3, 1.0); bx.set_ylim(-3.6, 0.3); bx.set_xticks([]); bx.set_yticks([])
bx.set_xlabel("fraction of fractures above the\nconductive aperture threshold, p"); bx.set_ylabel("effective permeability (log)")
for ax_, l in ((a, "a"), (bx, "b")):
    ax_.set_title(l + ".", loc="left", fontweight="bold")
    for sp in ("top", "right"): ax_.spines[sp].set_visible(False)
from matplotlib.lines import Line2D as L
bx.legend([L([], [], ls="", marker="o", ms=5.5, mfc="white", mec=INK, mew=1.2), L([], [], ls="", marker="v", ms=6, mfc="white", mec=INK, mew=1.2),
           L([], [], ls="", marker="o", ms=5.5, mfc=INK, mec=INK), L([], [], c=BLUE, lw=1.6), L([], [], c=ORNG, lw=1.6)],
          ["natural", "during injection", "residual (post-seismic)", "marginal links", "backbone"], fontsize=6.3, loc="lower right", frameon=False)
c = fig.add_subplot(gs[1, 0]); d = fig.add_subplot(gs[1, 1])
draw_lattice(c, "before", "c. natural: just below threshold")
draw_lattice(d, "after", "d. residual: aperture increment near injection")
d.text(0.5, -0.17, "teal: bonds made conductive by stimulation; orange: local closure, bypassed", transform=d.transAxes, ha="center", va="top", fontsize=6, color=INK2)
fig.get_layout_engine().set(h_pad=0.15)
fig.savefig("figS_concept_percolation_inset.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_concept_percolation_inset.pdf", bbox_inches="tight")
print("seed", seed)
