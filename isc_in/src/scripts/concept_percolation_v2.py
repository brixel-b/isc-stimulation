"""Conceptual percolation figure, v2 (revised after the DFN percolation test): stimulation as a local percolation event near the threshold.
a. connectivity (spanning-cluster strength) vs fraction of conductive fractures p, with trajectories for marginal links and backbone
b. effective permeability vs p
c-d. bond-percolation lattice before / after (same random field; aperture increment near injection points)."""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#777777"; BLUE, ORNG, TEAL, RED, GREY = "#1f5fc9", "#d98c1f", "#1b9e77", "#d95f02", "#c9c9c9"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
def sk(arts, s=0.4):
    return arts            # v2: smooth lines (no hand-drawn sketch effect)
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
fig = plt.figure(figsize=(7.4, 4.6), layout="constrained"); gs = fig.add_gridspec(2, 2, height_ratios=[0.72, 0.72])
top = gs[0, :].subgridspec(1, 5, width_ratios=[0.16, 1, 0.1, 1, 0.16]); a = fig.add_subplot(top[0, 1]); bx = fig.add_subplot(top[0, 3])
p = np.linspace(0.3, 1.0, 4000)
W = 0.045                                                                   # width of the soft transition (DFN: broad local threshold)
Ps = np.where(p > PC, ((p - PC)/(1 - PC))**0.2, 0.0); Ks = np.where(p > PC, ((p - PC)/(1 - PC))**1.3, 10**-3.5)
g = np.exp(-0.5*((p[:, None] - p[None, :])/W)**2); g /= g.sum(1, keepdims=True)
P = g @ Ps; K = 10**(g @ np.log10(np.maximum(Ks, 10**-3.5)))             # smoothed: soft transition around p_c
for ax_ in (a, bx):
    ax_.axvline(PC, c=INK2, lw=0.6, ls=(0, (3, 2))); ax_.axvspan(0.3, PC - 1.5*W, color="#f3f3f3", lw=0, zorder=0)
    for k_ in range(20):                                                    # shading fades through the finite-size transition
        x0 = PC - 1.5*W + k_*(3*W/20); ax_.axvspan(x0, x0 + 3*W/20, color="#f3f3f3", alpha=float(1 - k_/19), lw=0, zorder=0)
a.plot(p, Ps, c="#9a9a9a", lw=0.8, zorder=2); bx.plot(p, np.log10(np.maximum(Ks, 10**-3.5)), c="#9a9a9a", lw=0.8, zorder=2)   # infinite-network limit
sk(a.plot(p, P, c=INK, lw=1.8, zorder=3)); sk(bx.plot(p, np.log10(K), c=INK, lw=1.8, zorder=3))
a.text(PC - 0.012, 1.08, "threshold p$_c$", ha="right", fontsize=6.2, color=INK2); a.text(0.37, 0.25, "not connected\nto the backbone", ha="center", fontsize=6.4, color=INK2, rotation=90)
bx.text(0.39, -2.0, "no path to\nthe backbone", ha="center", fontsize=6.6, color=INK2)
# trajectories: marginal links (blue) and backbone (orange)
TR = {"marginal links": (BLUE, [0.46, 0.70, 0.56, 0.50]), "backbone": (ORNG, [0.80, 0.90, 0.84, 0.81])}
Pf = lambda q: float(np.interp(q, p, P))
Kf = lambda q: float(np.interp(q, p, np.log10(K)))
for name, (col, (q0, q1, q2, q3)) in TR.items():
    for ax_, fn in ((a, Pf), (bx, Kf)):
        pts = [(q, fn(q)) for q in (q0, q1, q2)]
        ax_.annotate("", xy=pts[1], xytext=pts[0], arrowprops=dict(arrowstyle="->", color=col, lw=1.4, connectionstyle="arc3,rad=-0.2"), zorder=4)
        ax_.annotate("", xy=pts[2], xytext=pts[1], arrowprops=dict(arrowstyle="->", color=col, lw=1.4, ls="--", connectionstyle="arc3,rad=-0.35"), zorder=4)
        for (q, y), mk, fc in zip(pts, ("o", "v", "o"), ("white", "white", col)):
            ax_.scatter(q, y, marker=mk, s=40, c=fc, edgecolor=col, lw=1.4, zorder=5)
a.annotate("patch at a cluster margin:\na local step of about +0.1 in p\n(network-wide only +0.4 to 2.7%)\nbridges it to the backbone", xy=(0.56, Pf(0.56)), xytext=(0.6, 0.06), fontsize=6.1, color=BLUE,
           arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6))
a.text(0.84, 1.16, "patch on the backbone:\nlocally far above p$_c$, smaller change", fontsize=6.2, color=ORNG, ha="center")
a.set_xlim(0.3, 1.0); a.set_ylim(-0.05, 1.32); a.set_xticks([]); a.set_yticks([])
a.set_xlabel("local fraction of conductive fractures\naround a stimulated fault patch, p"); a.set_ylabel("connectivity of the patch\nto the backbone")
bx.set_xlim(0.3, 1.0); bx.set_ylim(-3.6, 0.3); bx.set_xticks([]); bx.set_yticks([])
bx.set_xlabel("local fraction of conductive fractures\naround a stimulated fault patch, p"); bx.set_ylabel("effective permeability\nof the link (log)")
for ax_, l in ((a, "a"), (bx, "b")):
    ax_.set_title(l + ".", loc="left", fontweight="bold")
    for sp in ("top", "right"): ax_.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax_.spines[sp].set_color("#5a5a5a"); ax_.spines[sp].set_linewidth(0.6)
from matplotlib.lines import Line2D as L
bx.legend([L([], [], ls="", marker="o", ms=5.5, mfc="white", mec=INK, mew=1.2), L([], [], ls="", marker="v", ms=6, mfc="white", mec=INK, mew=1.2),
           L([], [], ls="", marker="o", ms=5.5, mfc=INK, mec=INK), L([], [], c=BLUE, lw=1.6), L([], [], c=ORNG, lw=1.6), L([], [], c=INK, lw=1.8), L([], [], c="#9a9a9a", lw=0.8)],
          ["natural", "during injection", "after stimulation", "at a cluster margin", "on the backbone", "finite fault patch", "infinite-network limit"], fontsize=5.6, loc="lower right", frameon=False, labelspacing=0.3, handlelength=1.4, bbox_to_anchor=(1.03, -0.02))
import pickle
from matplotlib.collections import LineCollection
LINK = '#8e3ab8'
EX = pickle.load(open('/home/claude/audited/dfnhm/examples/out/concept_campaign/perc_examples.pkl', 'rb'))
sub = gs[1, :].subgridspec(1, 5, width_ratios=[0.2, 1, 1, 1, 0.2], wspace=0.08)
names = dict(sparse='sparse network', baseline='baseline network', dense='dense network')
for j, (v, lab) in enumerate(zip(('sparse', 'baseline', 'dense'), 'cde')):
    E = EX[v]; ax = fig.add_subplot(sub[0, j + 1]); seg = E['seg']
    mids = np.array([0.5 * (u + w) for u, w in E['ivs'].values()]); cx, cy = mids.mean(0); R = 21
    MAG = '#c2185b'; LBLU = '#8fb8ef'
    ax.add_collection(LineCollection(seg[E['all'] & ~E['c0'] & ~E['c1']], colors='#ececec', linewidths=0.4))
    other = E['c0'] & E['c1'] & ~E['main1'] & ~E['main0']; ax.add_collection(LineCollection(seg[other], colors='#b5b5b5', linewidths=0.6))
    joined = E['c0'] & E['main1'] & ~E['main0']; ax.add_collection(LineCollection(seg[joined], colors=LBLU, linewidths=1.0))
    bb = E['main0'] & E['c1']; ax.add_collection(LineCollection(seg[bb], colors=ORNG, linewidths=1.2))
    ax.add_collection(LineCollection(seg[E['c1'] & ~E['c0']], colors=BLUE, linewidths=1.8))
    ax.add_collection(LineCollection(seg[E['c0'] & ~E['c1']], colors=MAG, linewidths=0.9))
    ax.set_xlim(cx - R, cx + R); ax.set_ylim(cy - R, cy + R); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color('#5a5a5a'); sp.set_linewidth(0.6)
    ax.set_title(f"{lab}.", loc='left', fontsize=8.5, fontweight='bold')
    ax.text(0.97, 0.97, {'sparse': 'sparse: P$_{21}$ = 0.4 m$^{-1}$', 'baseline': 'baseline: P$_{21}$ = 0.8 m$^{-1}$', 'dense': 'dense: P$_{21}$ = 1.2 m$^{-1}$'}[v], transform=ax.transAxes, ha='right', va='top', fontsize=6.8, color=INK, zorder=10, bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='none', alpha=0.9))
    if j == 0: ax.plot([cx - R + 2, cx - R + 12], [cy - R + 2, cy - R + 2], color=INK, lw=1.5); ax.text(cx - R + 7, cy - R + 3, '10 m', ha='center', va='bottom', fontsize=6.3)
from matplotlib.lines import Line2D as L2
fig.legend([L2([], [], c=ORNG, lw=1.6), L2([], [], c=BLUE, lw=2), L2([], [], c='#8fb8ef', lw=1.4), L2([], [], c='#b5b5b5', lw=1.2), L2([], [], c='#c2185b', lw=1.2)],
           ['backbone (largest connected group before)', 'marginal links (made conductive by stimulation)', 'clusters joined to the backbone', 'other conductive fractures', 'closed by stimulation'],
           loc='lower center', ncol=3, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, -0.09))
fig.get_layout_engine().set(h_pad=0.15)
fig.savefig("/home/claude/audited/figures_out/concept_percolation_v2.png", dpi=300, bbox_inches="tight"); fig.savefig("/home/claude/audited/figures_out/concept_percolation_v2.pdf", bbox_inches="tight")
print("seed", seed)
