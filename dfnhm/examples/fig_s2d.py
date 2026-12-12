"""S2d figure (descriptive, frozen outputs: out/s2d/pairs_s2d.csv tag s2d-results-2026-12-12; Krietsch 2020 Table 6.1; Villiger 2020
Table 3.1). (a) map in the model section plane: one v13 model network (realisation 27, geometry only - fault cores, damage zone,
background), HS seismicity projected (within 5 m of the plane), packed intervals, S1 / S3 stimulation intervals, cross-hole pairs by
class. (b) share of pairs with a stimulated-S1 endpoint by class (Wilson 95 % CI). (c) delta = d_S1 - d_S3 by class. (d) per stimulation:
local transmissivity gain (Krietsch) vs number of gained pairs touching the interval; marker size = seismogenic index (Villiger)."""
import os, sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
OUT = 'figures_out/s2d_fig_1'; assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf'))
import p2m_metrics as M
M.setup_env(); fw = M.forward(27); net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
ev, _ = M.projected_events(fw); S = fw.S; core = np.asarray(S['core'], bool); fz = np.asarray(S['fz'], bool); bh = np.asarray(S['bh'], bool)
T = pd.read_csv('out/s2d/pairs_s2d.csv'); K = pd.read_csv('../../data/villiger2020/hs_krietsch_table6_1.csv', comment='#').set_index('experiment')
V = pd.read_csv('../../data/villiger2020/hs_table3_1_villiger2020.csv', comment='#').set_index('experiment')
HSI = M.HSI; S1i = {HSI[h] for h in M.S1HS}; S3i = {HSI[h] for h in M.S3HS}
COL = dict(both='#2a6fdb', gained='#d1452f', lost='#8e44ad', neither='#16a085'); ORD = ['gained', 'both', 'neither']
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'legend.fontsize': 5.8})
fig = plt.figure(figsize=(7.4, 7.6)); gs = fig.add_gridspec(2, 3, height_ratios=[1.35, 1], hspace=0.55, wspace=0.6)

# (a) map
a = fig.add_subplot(gs[0, :]); W = {k: X[v] for k, v in net.wells.items()}
segs = np.stack([X[si], X[sj]], 1); kind = np.where(bh, 3, np.where(core, 0, np.where(fz, 1, 2)))
for k_, c, lw, lab in ((2, '#dcdcdc', 0.3, 'model fractures (background)'), (1, '#b8b8b8', 0.4, 'damage zone'), (0, '#6e6e6e', 0.9, 'fault cores (S1, S3)')):
    a.add_collection(LineCollection(segs[kind == k_], colors=c, lw=lw, zorder=1, label=lab))
a.scatter(ev[:, 0], ev[:, 1], s=0.5, color='#f2c14e', alpha=0.35, lw=0, zorder=2, rasterized=True, label='HS1-8 seismicity (projected)')
for cls, lw, al, z in (('neither', 0.4, 0.35, 3), ('both', 0.6, 0.6, 4), ('gained', 1.6, 0.95, 6), ('lost', 1.4, 0.9, 5)):
    first = True
    for r in T[T.class_3 == cls].itertuples():
        if r.source in W and r.obs in W:
            p = np.array([W[r.source], W[r.obs]]); a.plot(p[:, 0], p[:, 1], color=COL[cls], lw=lw, alpha=al, zorder=z, label=f'{cls} pair' if first else None); first = False
for k, p in W.items():
    if k in S1i: a.scatter(*p, marker='*', s=90, color='k', zorder=8, label='S1 stimulation interval' if k == 'inj1p1' else None)
    elif k in S3i: a.scatter(*p, marker='s', s=28, facecolor='white', edgecolor='k', lw=1, zorder=8, label='S3 stimulation interval' if k == 'inj1p4' else None)
    else: a.scatter(*p, s=8, color='k', zorder=7, label='other packed interval' if k == 'inj2p4' else None)
    if k in S1i | S3i: a.annotate([h for h, v in HSI.items() if v == k][0], p, xytext=(4, 4), textcoords='offset points', fontsize=6, zorder=9)
xs = np.array(list(W.values())); a.set_xlim(xs[:, 0].min() - 12, xs[:, 0].max() + 12); a.set_ylim(xs[:, 1].min() - 10, xs[:, 1].max() + 10)
a.set_aspect('equal'); a.set_xlabel('Section x (m)'); a.set_ylabel('Section y (m)')
a.set_title('a  Gained pairs start or end at the S1 stimulation intervals (model network 27 shown for geometry only)', loc='left')
a.legend(loc='center left', bbox_to_anchor=(1.01, 0.5), fontsize=6)

# (b) share with an S1-stimulated endpoint
b = fig.add_subplot(gs[1, 0]); b.set_box_aspect(1)
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return p, c - h, c + h
for i, c in enumerate(ORD):
    m = T[T.class_3 == c]; k = int((m.source.isin(S1i) | m.obs.isin(S1i)).sum()); p, lo, hi = wilson(k, len(m))
    b.bar(i, p * 100, 0.62, color=COL[c]); b.errorbar(i, p * 100, yerr=[[100 * (p - lo)], [100 * (hi - p)]], color='k', lw=0.8, capsize=2); b.text(i, hi * 100 + 3, f'{k}/{len(m)}', ha='center', fontsize=6)
b.set_xticks(range(3), ORD); b.set_ylim(0, 115); b.set_ylabel('Pairs with an S1-stimulated endpoint (%)'); b.set_title('b  Endpoints', loc='left')

# (c) delta by class
c_ = fig.add_subplot(gs[1, 1]); c_.set_box_aspect(1); rng = np.random.default_rng(0)
for i, c in enumerate(ORD):
    v = T[T.class_3 == c].delta.values; c_.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=6, color=COL[c], lw=0, alpha=0.8); c_.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color='k', lw=1.2)
c_.axhline(0, color='#666666', lw=0.6, ls=':'); c_.set_xticks(range(3), ORD); c_.set_ylabel('d_S1 − d_S3 (m)  (< 0: closer to S1)'); c_.set_title('c  Path proximity (S2d)', loc='left')
c_.text(0.02, 0.02, 'p = 1.5e-4 (within source, gained vs both)', transform=c_.transAxes, fontsize=5.5)

# (d) per stimulation
d = fig.add_subplot(gs[1, 2]); d.set_box_aspect(1)
for h, k in HSI.items():
    ng = int(((T.class_3 == 'gained') & ((T.source == k) | (T.obs == k))).sum()); dT = np.log10(K.loc[h, 'T1_m2s'] / K.loc[h, 'T0_m2s']); si_ = V.loc[h, 'seismogenic_index']
    d.scatter(dT, ng, s=12 * (10 + si_) ** 1.6, marker='*' if h in M.S1HS else 's', facecolor='k' if h in M.S1HS else 'white', edgecolor='k', lw=0.8, zorder=3)
    d.annotate(h, (dT, ng), xytext=(5, 3), textcoords='offset points', fontsize=6)
d.set_xlabel('Local Δlog T at the interval (Krietsch)'); d.set_ylabel('Gained pairs touching the interval'); d.set_xlim(-0.4, 3.8); d.set_ylim(-1, None)
d.set_title('d  Per stimulation', loc='left')
d.legend(handles=[Line2D([], [], marker='*', color='k', ls='none', ms=8, label='S1 stimulation'), Line2D([], [], marker='s', mfc='white', mec='k', ls='none', ms=5, label='S3 stimulation'),
                  Line2D([], [], marker='o', mfc='none', mec='#888888', ls='none', ms=4, label='small = low seismogenic index'), Line2D([], [], marker='o', mfc='none', mec='#888888', ls='none', ms=9, label='large = high (more seismic)')],
         loc='upper center', bbox_to_anchor=(0.5, -0.3), fontsize=5.5)
fig.savefig(OUT + '.png', dpi=250, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print('ok')
