"""Concept figure, redrawn 12 Dec 2026 from MEASURED per-stimulation data (replaces the v9-model step sizes of the 5 Dec concept figure).
(a) percolation sketch: network connectivity vs fraction of connected fractures p (schematic curve, pc marked). Six stimulations in
    chronological order; each step length in p is proportional to the measured local transmissivity gain at the stimulated interval
    (Krietsch 2020, Table 6.1) - the curve and the scaling are schematic, the ORDER and RELATIVE step sizes are data. The natural state
    'just above pc' is a hypothesis (tested by P2M R1).
(b) per stimulation (chronological): local dlog T (Krietsch), new cross-hole couplings touching the interval (FLD3/S2d), seismogenic
    index (Villiger 2020, Table 3.1) - three separate axes (no dual axis).
(c) mechanism cartoon: a seismic, already-open backbone (S3) and a poorly connected S1 fracture linked through one constriction;
    stimulation dilates the constriction (shear dilation) and the fracture joins the connected network."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
OUT = 'figures_out/concept_measured_7'; assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf'))
K = pd.read_csv('../../data/villiger2020/hs_krietsch_table6_1.csv', comment='#').set_index('experiment')
V = pd.read_csv('../../data/villiger2020/hs_table3_1_villiger2020.csv', comment='#').set_index('experiment')
T = pd.read_csv('out/s2d/pairs_s2d.csv')
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']; S1 = {'HS2', 'HS3', 'HS8', 'HS1'}
IV = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1')
C1, C3, INK, INK2 = '#2a6fdb', '#d1452f', '#222222', '#6b6b6b'; col = lambda h: C1 if h in S1 else C3
dT = {h: float(np.log10(K.loc[h, 'T1_m2s'] / K.loc[h, 'T0_m2s'])) for h in ORDER}
ng = {h: int(((T.class_3 == 'gained') & ((T.source == IV[h]) | (T.obs == IV[h]))).sum()) for h in ORDER}
si = {h: float(V.loc[h, 'seismogenic_index']) for h in ORDER}
plt.rcParams.update({'font.size': 7.5, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
fig = plt.figure(figsize=(7.4, 4.9)); gs = fig.add_gridspec(3, 3, width_ratios=[1.45, 0.9, 1.05], hspace=0.55, wspace=0.42)

# (a) percolation sketch
a = fig.add_subplot(gs[:, 0]); PC = 0.5; q = np.linspace(0.3, 1.0, 3000); Ps = np.clip((q - PC) / (1 - PC), 0, None) ** 0.25
W = 0.012; g = np.exp(-0.5 * ((q[:, None] - q[None, :]) / W) ** 2); g /= g.sum(1, keepdims=True); Pc = g @ Ps; f = lambda x: float(np.interp(x, q, Pc))
a.axvspan(0.3, PC, color='#f1f1f1', lw=0); a.axvline(PC, color=INK2, lw=0.8, ls=(0, (3, 2)))
a.plot(q, Pc, color=INK, lw=2.6, zorder=2); a.text(PC - 0.008, 0.22, 'threshold\np$_c$', ha='right', fontsize=7.0, color=INK2)
a.text(0.31, 0.10, 'disconnected', fontsize=6.3, color=INK2)
x = 0.53; scale = 0.4 / sum(dT.values()); a.scatter([x], [f(x)], s=55, facecolor='white', edgecolor=INK, lw=1.4, zorder=6)
a.annotate('natural state\n(hypothesis: just above p$_c$)', (x, f(x)), xytext=(0.6, 0.18), fontsize=6.8, color=INK, arrowprops=dict(arrowstyle='-', color=INK2, lw=0.6))
LOFF = dict(HS2=(4, -14), HS5=(8, 1), HS3=(6, -11), HS8=(6, -11), HS1=(-8, 7))
for i, h in enumerate(ORDER):
    x1 = x + scale * dT[h]
    if dT[h] > 0.05:
        a.add_patch(FancyArrowPatch((x, f(x)), (x1, f(x1)), arrowstyle='-|>', mutation_scale=9, lw=1.5, color=col(h), connectionstyle='arc3,rad=-0.35', shrinkA=3, shrinkB=3, zorder=4))
        a.scatter([x1], [f(x1)], s=28, color=col(h), zorder=5)
        a.annotate(f'{i + 1} {h}', (x1, f(x1)), xytext=LOFF[h], textcoords='offset points', fontsize=6.8, color=col(h), fontweight='bold')
    else:
        a.annotate(f'{i + 1} {h}: no step', (x, f(x)), xytext=(-52, 48), textcoords='offset points', fontsize=6.8, color=col(h), fontweight='bold',
                   arrowprops=dict(arrowstyle='-', color=col(h), lw=0.6))
    x = x1
a.text(0.97, 1.08, 'ceiling: gains stop at\nthe backbone level', ha='right', fontsize=6.6, color=INK2)
a.set_xlim(0.3, 1.0); a.set_ylim(-0.05, 1.28); a.set_xticks([PC], ['p$_c$']); a.set_yticks([])
a.set_xlabel('fraction of connected fractures, p'); a.set_ylabel('network connectivity')
a.set_title('a  Stimulations in chronological order', loc='left', fontsize=7.5)
a.text(0.32, 1.22, 'step length ∝ measured local gain\n(curve and scale schematic)', fontsize=6.3, color=INK2, va='top')
a.spines['top'].set_visible(True); a.spines['right'].set_visible(True)

# (b) per-stimulation data, three axes
xs = np.arange(len(ORDER)); cols = [col(h) for h in ORDER]
for r, (vals, lab, ttl) in enumerate(((dT, 'local Δlog T', 'b  Local T gain (Krietsch)'), (ng, 'new couplings', 'New cross-hole couplings'),
                                       (si, 'seismogenic index', 'Seismicity (Villiger)'))):
    b = fig.add_subplot(gs[r, 1]); base = -8.5 if r == 2 else 0; b.bar(xs, [vals[h] - base for h in ORDER], 0.66, bottom=base, color=cols)
    b.set_xticks(xs, ORDER if r == 2 else [''] * 6, fontsize=6.5); b.set_ylabel(lab, fontsize=6.5); b.set_title(ttl, loc='left', fontsize=7)
    for xx, h in zip(xs, ORDER): b.text(xx, vals[h], f'{vals[h]:.1f}' if r != 1 else str(vals[h]), ha='center', va='bottom', fontsize=5.5)
    b.set_ylim((-8.5, -1.5) if r == 2 else (0, max(vals.values()) * 1.25))
fig.text(0.685, 0.17, 'Seismicity outlines the already-open\nbackbone; connectivity is gained where\na poorly connected fracture is opened.', fontsize=6.6, color=INK)
fig.text(0.40, 0.005, 'chronological order; blue = S1 (ductile), red = S3 (brittle-ductile)', fontsize=6.3, color=INK2)

# (c) pipe cartoon: one pipe = one fracture; pipe width = local aperture along the fracture
from matplotlib.patches import Polygon
def tube(ax, p0, p1, wfun, fc, alpha=1.0, n=120):
    p0, p1 = np.array(p0, float), np.array(p1, float); t = np.linspace(0, 1, n); d = p1 - p0; L = np.hypot(*d); nrm = np.array([-d[1], d[0]]) / L
    ax_ = p0 + t[:, None] * d; w = wfun(t)[:, None] / 2; up, lo = ax_ + w * nrm, ax_ - w * nrm
    ax.add_patch(Polygon(np.vstack([up, lo[::-1]]), closed=True, fc=fc, ec='#444444', lw=0.6, alpha=alpha, zorder=3))
    ax.plot(*(ax_ + 0.25 * w * nrm).T, color='white', lw=0.8, alpha=0.45, zorder=4)            # highlight -> tube look
BB0, BB1 = (0.3, 4.3), (10.1, 4.3)                                                            # S3 backbone fracture
S1a, S1b = (1.6, 0.6), (6.0, 4.3)                                                             # S1 fracture, stimulated at S1a, meets the backbone at S1b
for r, (ttl, opened) in enumerate((('c  Before: the S1 fracture meets the backbone\n    through a constriction', False), ('After: the constriction is dilated and the\n    S1 fracture joins the connected network', True))):
    c = fig.add_subplot(gs[r, 2]); c.set_xlim(0, 10.4); c.set_ylim(-0.3, 5.8); c.set_aspect('equal'); c.axis('off'); c.set_title(ttl, loc='left', fontsize=7)
    tube(c, BB0, BB1, lambda t: 0.62 + 0.06 * np.sin(9 * t), C3)
    neck = 0.10 if not opened else 0.40
    tube(c, S1a, S1b, lambda t: 0.42 - (0.42 - neck) * np.exp(-0.5 * ((t - 0.8) / 0.06) ** 2), C1, alpha=1.0 if opened else 0.55)
    rng = np.random.default_rng(3); ex = rng.uniform(0.8, 9.6, 26); c.scatter(ex, 4.3 + rng.normal(0, 0.18, 26), s=5, color='#e0a800', ec='none', zorder=5)
    c.scatter(*S1a, marker='*', s=80, color='k', zorder=6); c.text(S1a[0] - 1.2, S1a[1] - 0.8, 'stimulated interval', fontsize=6.0)
    c.text(10.3, 5.0, 'backbone fracture (S3), seismic', ha='right', fontsize=6.3, color=C3)
    c.text(3.9, 1.5, 'S1 fracture', fontsize=6.3, color=C1, rotation=40, rotation_mode='anchor')
    nk = np.array(S1a) + 0.8 * (np.array(S1b) - np.array(S1a))
    c.annotate('dilated by shear slip\n(mostly aseismic)' if opened else 'constriction', nk, xytext=(6.9, 1.6), fontsize=6.0, color=INK, arrowprops=dict(arrowstyle='-', lw=0.6, color=INK2))
c.text(0.0, -0.75, 'one pipe = one fracture; width = local aperture', fontsize=5.8, color=INK2)
fig.savefig(OUT + '.png', dpi=250, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print(dT, ng, si)
