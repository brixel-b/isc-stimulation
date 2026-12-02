"""Conceptual figure: one residual-opening mechanism across three nested fault-zone scales (2D DFN sketches)."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import ConnectionPatch, Rectangle, FancyArrowPatch, Polygon
from matplotlib.collections import LineCollection
INK, INK2 = '#222222', '#6b6b6b'; ORG, BLU, RED, GRY, CORE = '#f47230', '#257de0', '#c0392b', '0.62', '#cfc6b8'
plt.rcParams.update({'font.size': 7, 'font.family': 'DejaVu Sans', 'text.color': INK})
rng = np.random.default_rng(7)
fig = plt.figure(figsize=(7.2, 3.7))
axA = fig.add_axes([0.01, 0.30, 0.26, 0.585]); axB = fig.add_axes([0.31, 0.30, 0.30, 0.585]); axC = fig.add_axes([0.64, 0.30, 0.355, 0.585])
axE = fig.add_axes([0, 0, 1, 0.27]); axE.set_xlim(0, 100); axE.set_ylim(0, 27); axE.axis('off')
def damage_zone(p0, p1, n, scale, lmin, lmax, spread_deg, rng):
    p0, p1 = np.array(p0, float), np.array(p1, float); t = (p1 - p0) / np.linalg.norm(p1 - p0); nrm = np.array([-t[1], t[0]]); segs = []
    for _ in range(n):
        s = rng.uniform(0, 1); d = rng.choice([-1, 1]) * rng.exponential(scale); c = p0 + s * (p1 - p0) + d * nrm
        ang = np.arctan2(t[1], t[0]) + np.radians(rng.normal(0, spread_deg)) * (1 if rng.random() < 0.7 else 0) + (np.radians(rng.choice([55, -55])) if rng.random() >= 0.7 else 0)
        L = lmin * (1 - rng.random() * (1 - (lmin / lmax) ** 1.6)) ** (-1 / 1.6); u = np.array([np.cos(ang), np.sin(ang)])
        segs.append([c - L / 2 * u, c + L / 2 * u])
    return segs
def background(n, box, lmin, lmax, rng):
    x0, x1, y0, y1 = box; segs = []
    for _ in range(n):
        c = np.array([rng.uniform(x0, x1), rng.uniform(y0, y1)]); ang = rng.choice([np.radians(rng.normal(60, 15)), np.radians(rng.normal(-40, 15))])
        L = lmin * (1 - rng.random() * (1 - (lmin / lmax) ** 1.8)) ** (-1 / 1.8); u = np.array([np.cos(ang), np.sin(ang)]); segs.append([c - L / 2 * u, c + L / 2 * u])
    return segs
def clean(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color(INK2); s.set_linewidth(0.6)
# ======================= a. single fracture (mm) ==========================
ax = axA; ax.set_xlim(0, 10); ax.set_ylim(0, 13.6); clean(ax)
x = np.linspace(0.6, 9.4, 300)
def rough(seed, amp=0.18):
    r = np.random.default_rng(seed); y = np.zeros_like(x)
    for k in range(1, 30): y += amp * k ** -0.9 * np.sin(2 * np.pi * k * x / 8.8 + r.uniform(0, 2 * np.pi))
    return y
w = rough(3); states = [(10.6, 0.22, 0.0, 'in situ: b₀ under σ′ₙ', GRY), (6.2, 0.62, 0.55, 'injection: slip u, dilation δ ≈ 80 µm', ORG), (1.8, 0.40, 0.55, 'after: re-closed, Δb = 34–63 µm kept', ORG)]
for yc, gap, shift, lab, col in states:
    top = yc + gap / 2 + np.interp(x - shift, x, w, period=8.8); bot = yc - gap / 2 + w
    ax.fill_between(x, top, top + 1.0, color='#e6e1d8', lw=0); ax.fill_between(x, bot - 1.0, bot, color='#e6e1d8', lw=0)
    ax.plot(x, top, color=INK2, lw=0.7); ax.plot(x, bot, color=INK2, lw=0.7)
    ax.fill_between(x, bot, top, where=top > bot, color=col if col != GRY else '#bcd3ee', alpha=0.55 if col != GRY else 0.8, lw=0)
    ax.text(0.6, yc + gap / 2 + 1.25, lab, fontsize=6.0, color=INK)
ax.annotate('', (9.2, 7.0), (7.4, 7.0), arrowprops=dict(arrowstyle='-|>', color=INK, lw=0.7, mutation_scale=6)); ax.text(8.3, 7.15, 'u', fontsize=6, ha='center', va='bottom')
for xa in (2.5, 5.0, 7.5): ax.annotate('', (xa, 12.95), (xa, 13.45), arrowprops=dict(arrowstyle='-|>', color=INK2, lw=0.6, mutation_scale=5)); ax.annotate('', (xa, 0.85), (xa, 0.35), arrowprops=dict(arrowstyle='-|>', color=INK2, lw=0.6, mutation_scale=5))
ax.text(8.4, 13.05, 'σ′ₙ', fontsize=6, color=INK2)
ax.set_title('a.  Fracture (mm–cm)', loc='left', fontsize=7.5, weight='bold')
# ======================= b. fault zone at interval scale (m) ==========================
ax = axB; ax.set_xlim(0, 4); ax.set_ylim(0, 4); clean(ax); ax.set_aspect('equal')
c0, c1 = np.array([0.0, 0.75]), np.array([4.0, 3.15])
segs = damage_zone(c0, c1, 75, 0.45, 0.12, 1.4, 12, rng); ax.add_collection(LineCollection(segs, colors=GRY, lw=0.45))
t = (c1 - c0) / np.linalg.norm(c1 - c0); nrm = np.array([-t[1], t[0]])
core = np.array([c0 + 0.07 * nrm, c1 + 0.07 * nrm, c1 - 0.07 * nrm, c0 - 0.07 * nrm]); ax.add_patch(Polygon(core, fc=CORE, ec=INK2, lw=0.5))
bx = 1.95; ax.plot([bx, bx], [0, 4], color=INK, lw=2.4, solid_capstyle='butt'); ax.plot([bx, bx], [0, 4], color='white', lw=1.2, solid_capstyle='butt')
yi0, yi1 = 1.25, 2.85
for yy in (yi0, yi1): ax.add_patch(Rectangle((bx - 0.09, yy - 0.06), 0.18, 0.12, fc=INK, ec='none'))
ax.annotate('', (bx - 0.28, yi0), (bx - 0.28, yi1), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.6, mutation_scale=5)); ax.text(bx - 0.34, (yi0 + yi1) / 2, 'L', ha='right', va='center', fontsize=7, style='italic')
dom = [np.array([1.2, 1.55]), np.array([2.9, 2.35])]; ax.plot(*np.array(dom).T, color=ORG, lw=2.2, solid_capstyle='round')
ev = dom[0] + rng.uniform(0.1, 0.9, 9)[:, None] * (dom[1] - dom[0]) + rng.normal(0, 0.05, (9, 2)); ax.plot(*ev.T, '*', ms=4.5, color='k', mec='white', mew=0.3)
for p, q in [([2.2, 2.9], [3.1, 3.3]), ([1.0, 0.6], [2.3, 1.2])]: ax.plot(*np.array([p, q]).T, color=BLU, lw=1.2, solid_capstyle='round')
ax.text(2.45, 1.55, 'event-hosting\nfracture: +Δb', fontsize=5.8, color=ORG, va='top')
ax.text(0.08, 3.85, 'damage zone', fontsize=5.8, color=INK2, va='top'); ax.text(3.2, 3.42, 'core', fontsize=5.8, color=INK2, rotation=31)
ax.text(2.25, 0.3, 'packed\ninterval', fontsize=5.8, color=INK2); ax.text(0.55, 0.95, 'closed', fontsize=5.8, color=BLU)
zb = Rectangle((1.9, 1.78), 0.42, 0.42, fill=False, ec=INK, lw=0.6, ls='--'); ax.add_patch(zb)
ax.set_title('b.  Fault zone at the interval (m)', loc='left', fontsize=7.5, weight='bold')
# ======================= c. network of fault zones (10s of m) ==========================
ax = axC; ax.set_xlim(0, 40); ax.set_ylim(0, 34); clean(ax); ax.set_aspect('equal')
F3 = (np.array([2, 6]), np.array([38, 30])); F1 = (np.array([4, 31]), np.array([30, 2])); F1b = (np.array([16, 33]), np.array([39, 12]))
bg = background(70, (0, 40, 0, 34), 0.8, 7, rng); ax.add_collection(LineCollection(bg, colors='0.82', lw=0.4))
for (p, q), n, sc in ((F3, 140, 1.4), (F1, 90, 1.0), (F1b, 70, 0.9)):
    ax.add_collection(LineCollection(damage_zone(p, q, n, sc, 0.4, 3.5, 12, rng), colors=GRY, lw=0.4)); ax.plot(*np.array([p, q]).T, color=CORE, lw=3.0, solid_capstyle='round', zorder=2); ax.plot(*np.array([p, q]).T, color=INK2, lw=0.5, zorder=2)
ax.text(36.8, 27.0, 'S3', fontsize=6.5, weight='bold', color=INK2); ax.text(4.5, 32.0, 'S1', fontsize=6.5, weight='bold', color=INK2); ax.text(36.5, 14.0, 'S1′', fontsize=6.5, weight='bold', color=INK2)
src, obs = np.array([14.0, 14.0]), np.array([30.0, 26.5])
for w_, lab in ((src, 'source'), (obs, 'observer')):
    ax.plot([w_[0], w_[0]], [w_[1] - 9 if lab == 'source' else w_[1] - 13, w_[1] + 5], color=INK, lw=1.6, solid_capstyle='butt', zorder=4); ax.plot(*w_, 's', ms=4.5, color=INK, mec='white', mew=0.4, zorder=5)
    ax.text(w_[0] - 0.8, w_[1] + 4.0, lab, fontsize=5.8, color=INK, zorder=6, ha='right')
cloud = src + rng.normal(0, 1, (160, 2)) @ np.array([[3.4, 2.3], [-0.9, 1.3]]); ax.scatter(*cloud.T, s=1.6, color='k', alpha=0.45, lw=0, zorder=3)
pre = np.array([src, [19.5, 18.2], [23.0, 16.5], [26.5, 21.7], [27.2, 23.9], obs]); bott = (2, 3)
ax.plot(*pre.T, color=BLU, lw=1.1, ls=(0, (3, 1.5)), zorder=5); ax.plot(*pre[[bott[0], bott[1]]].T, color=RED, lw=2.0, zorder=6)
ax.text(22.0, 13.4, 'bottleneck', fontsize=5.8, color=RED)
bridge = np.array([[17.2, 18.6], [20.6, 23.6]]); post = np.array([src, [17.2, 18.6], [20.6, 23.6], [24.5, 25.0], obs])
ax.plot(*post.T, color=ORG, lw=1.4, zorder=5); ax.plot(*bridge.T, color=ORG, lw=2.6, solid_capstyle='round', zorder=6)
ax.text(10.5, 24.3, 'opened bridge\nbetween zones', fontsize=5.8, color=ORG)
zc = Rectangle((12.6, 12.6), 2.8, 2.8, fill=False, ec=INK, lw=0.6, ls='--'); ax.add_patch(zc)
ax.plot([2, 7], [1.5, 1.5], color=INK, lw=1.2); ax.text(4.5, 2.1, '5 m', ha='center', fontsize=5.8)
ax.set_title('c.  Network of fault zones (10s of m)', loc='left', fontsize=7.5, weight='bold')
h = [plt.Line2D([], [], color=BLU, ls=(0, (3, 1.5)), lw=1.1), plt.Line2D([], [], color=ORG, lw=1.4), plt.Line2D([], [], marker='.', ls='none', color='k', ms=4)]
ax.legend(h, ['path before', 'path after', 'seismicity'], fontsize=5.6, loc='lower right', frameon=True, framealpha=0.9, edgecolor='none', handlelength=1.8)
axB.text(2.34, 2.22, 'a', fontsize=6.5, weight='bold', va='bottom')
axC.text(15.7, 11.4, 'b', fontsize=6.5, weight='bold', va='bottom')
# ======================= equations and interactions ==========================
def ebox(x, w, title, lines, col):
    axE.add_patch(matplotlib.patches.FancyBboxPatch((x, 11.0), w, 13.5, boxstyle='round,pad=0.3,rounding_size=1.2', fc='white', ec=col, lw=0.9))
    axE.text(x + 1, 23.4, title, fontsize=6.6, weight='bold', color=col, va='top')
    axE.text(x + 1, 19.6, lines, fontsize=6.4, va='top', linespacing=1.45)
ebox(1, 25, 'Residual opening', 'Δb = δ − closure(σ′ₙ)\n$T_* = \\rho g\\,\\Delta b^3/12\\mu$', ORG)
ebox(31, 30, 'Interval permeability', '$k_1^{1/3} = k_0^{1/3} + k_*^{1/3}$\n$k_* = \\Delta b^3/12L$ ;  weak zones gain most', ORG)
ebox(64, 35.5, 'Link diffusivity', '$D_1^{1/3} = D_0^{1/3} + D_*^{1/3}$ ,  $D_* \\approx T_*/S$\nopened bottlenecks and bridges: S_app ↓, D ↑', ORG)
for x0, x1, lab in ((26.3, 30.7, 'Δb'), (61.3, 63.7, 'T*')):
    axE.annotate('', (x1, 18.0), (x0, 18.0), arrowprops=dict(arrowstyle='-|>', color=INK, lw=1.0, mutation_scale=8)); axE.text((x0 + x1) / 2, 19.1, lab, ha='center', fontsize=6.2, weight='bold')
axE.annotate('', (13, 10.7), (82, 10.7), arrowprops=dict(arrowstyle='-|>', color=INK2, lw=0.8, mutation_scale=7, connectionstyle='bar,fraction=-0.035'))
axE.text(47.5, 2.0, 'feedback: network stress and jacking pressure set σ′ₙ, hence how much of δ is kept;  seismicity marks where Δb is applied, not how much', ha='center', fontsize=6.0, color=INK2, style='italic')
fig.savefig('concept_scales.pdf'); fig.savefig('concept_scales.png', dpi=300); fig.savefig('concept_scales.svg')
