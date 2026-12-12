"""FLD3 figures (descriptive, from the frozen FLD3 outputs, tag fld3-results-2026-12-12). Panel c recomputes the pre-registered rotated-cloud
null (48 rotations, fs8_moment.rotated) to show its distribution; panel e is the post hoc within-source check (12 Dec).
Palette validated (dataviz validate_palette.js, light): both #2a6fdb, gained #d1452f, lost #8e44ad, neither #16a085; seismicity grey (context)."""
import os, sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
OUT = 'figures_out/fld3_fig_3'
assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf')), 'output exists'
import fs8_moment as F
COL = dict(both='#2a6fdb', gained='#d1452f', lost='#8e44ad', neither='#16a085'); ORDER = ['both', 'gained', 'lost', 'neither']
LAB = dict(both='responds before and after', gained='gained a response', lost='lost a response', neither='no response either time')
T = pd.read_csv('out/fld3/pairs.csv'); S = json.load(open('figures_out/fld3_summary.json'))
IC = pd.read_csv('../../data/ISC_interval_coordinates.csv'); IC['key'] = IC.interval.str.replace('.', '', regex=False).str.lower(); IC = IC.set_index('key')
mid = lambda k: IC.loc[k, ['x_mid', 'y_mid', 'z_mid']].values.astype(float)
G = json.load(open('../field/site_geom.json')); c0 = np.array(G['c0'], float); Vt = np.array(G['Vt'], float)
proj = lambda X: np.c_[(X - c0) @ Vt[1], -((X - c0) @ Vt[0])]

plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'legend.fontsize': 6})
fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.4), gridspec_kw=dict(wspace=0.75, hspace=0.95)); ax = ax.ravel()
for a in ax: a.set_box_aspect(1)

# a: gained vs lost at three thresholds
th = ['2', '3', '5']; x = np.arange(3); w = 0.36
for j, (k, dx) in enumerate((('gained', -w / 2), ('lost', w / 2))):
    v = [S['counts'][t].get(k, 0) for t in th]; a = ax[0]
    a.bar(x + dx, v, w * 0.92, color=COL[k], label=LAB[k])
    for xi, vi in zip(x + dx, v): a.text(xi, vi + 0.4, str(vi), ha='center', va='bottom', fontsize=6)
ax[0].set_xticks(x, [f'{t}σ' for t in th]); ax[0].set_xlabel('Detection threshold'); ax[0].set_ylabel('Source–observer pairs')
ax[0].set_title('a  Gains outnumber losses', loc='left'); ax[0].legend(loc='upper center', bbox_to_anchor=(0.5, -0.3))

# b: seismic share by class
a = ax[1]; rng = np.random.default_rng(0)
for i, k in enumerate(ORDER):
    v = T[T.class_3 == k].seis_share.values
    a.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=7, color=COL[k], alpha=0.75, edgecolors='none', label=f'{LAB[k]} (n = {len(v)})')
    if len(v) > 2: a.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color='k', lw=1.2)
a.axhline(S['S2']['null_p95'], color='#555555', lw=0.8, ls='--', label='rotated clouds, p95 of gained median')
a.set_xticks(range(4), ['both', 'gained', 'lost', 'neither']); a.set_ylabel('HS event share within 2 m'); a.set_yscale('linear')
a.set_ylim(-0.02, 0.7); a.set_title('b  Seismicity along each pair path', loc='left')
h, l = a.get_legend_handles_labels(); a.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, -0.3), fontsize=5.5)

# c: rotated null of the gained median
def shares(P):
    return np.array([float(np.mean(F.segdist(P, mid(s), mid(o)) <= 2.0)) for s, o in zip(T.source, T.obs)])
gm = T.class_3 == 'gained'; null = np.array([np.median(shares(F.rotated(sd))[gm.values]) for sd in range(48)])
a = ax[2]; a.hist(null, bins=12, color='#bdbdbd', edgecolor='white', label='gained median, 48 rotated clouds')
a.legend_ = None
a.axvline(S['S2']['gained_median_share'], color=COL['gained'], lw=1.6, label=f"gained median, observed ({S['S2']['gained_median_share']:.3f})")
a.axvline(S['S2']['both_median_share'], color=COL['both'], lw=1.2, ls='--', label=f"both median, observed ({S['S2']['both_median_share']:.3f})")
a.set_xlabel('Median share of HS events within 2 m'); a.set_ylabel('Rotations'); a.set_title('c  Against randomly rotated clouds', loc='left')
a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.3), fontsize=5.5)

# d: map in the section plane
a = ax[3]; P = proj(F.P0); a.scatter(P[:, 0], P[:, 1], s=0.4, color='#c8c8c8', edgecolors='none', rasterized=True, label='HS1–HS8 events')
V = pd.read_csv('../../data/seismic_catalogue_viewer.csv'); V = V[(V.hs == 'HS4') & (V.y < 102.5)]; X = V[['x', 'y', 'z']].values
dd, dp = np.radians(38), np.radians(37); n = np.array([np.sin(dp) * np.sin(dd), np.sin(dp) * np.cos(dd), np.cos(dp)]); C4 = proj(X[np.abs(X @ n - 79.96) < 0.3])
a.scatter(C4[:, 0], C4[:, 1], s=1.2, color='#333333', marker='x', lw=0.4, label='new tensile fracture C4')
for k, lw, z in (('both', 0.6, 2), ('lost', 1.4, 4), ('gained', 1.4, 3)):
    first = True
    for r in T[T.class_3 == k].itertuples():
        p = proj(np.array([mid(r.source), mid(r.obs)])); a.plot(p[:, 0], p[:, 1], color=COL[k], lw=lw, alpha=0.8 if k != 'both' else 0.45, zorder=z, label=LAB[k] if first else None); first = False
ivs = sorted(set(T.source) | set(T.obs)); Q = proj(np.array([mid(k) for k in ivs])); a.scatter(Q[:, 0], Q[:, 1], s=6, color='k', zorder=5, label='packer intervals')
a.set_aspect('equal', adjustable='datalim'); a.set_xlabel('Along section (m)'); a.set_ylabel('Across section (m)'); a.set_title('d  Paths and seismicity', loc='left')
a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.3), fontsize=5.5, ncol=2, markerscale=3)

# e: within-source check (post hoc)
a = ax[4]; rows = []
for s, d in T.groupby('source'):
    g, b = d[d.class_3 == 'gained'].seis_share, d[d.class_3 == 'both'].seis_share
    if len(g) and len(b): rows.append((s, b.median(), g.median(), len(g), len(b)))
for i, (s, b, g, ng, nb) in enumerate(rows):
    a.plot([i, i], [b, g], color='#9a9a9a', lw=0.8); a.scatter([i], [b], s=14, color=COL['both'], zorder=3, label=LAB['both'] if i == 0 else None)
    a.scatter([i], [g], s=14, color=COL['gained'], zorder=3, label=LAB['gained'] if i == 0 else None); a.text(i, max(b, g) + 0.03, f'{ng}/{nb}', ha='center', fontsize=5)
a.set_xticks(range(len(rows)), [r[0].upper()[:4] + '.' + r[0].upper()[4:] for r in rows], rotation=60, fontsize=5.5); a.set_ylabel('Median share within 2 m')
a.set_ylim(-0.02, 0.7); a.set_title('e  Within each source (post hoc)', loc='left')
a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.38), fontsize=5.5); a.text(0.98, 0.97, 'labels: n gained / n both', transform=a.transAxes, ha='right', va='top', fontsize=5)

# f: share of paths passing near an HS cloud centroid
a = ax[5]; cs = S['S2']['cluster_share']; ks = [k for k in ORDER if k in cs]
for i, k in enumerate(ks):
    n_k = int((T.class_3 == k).sum()); a.bar(i, cs[k] * 100, 0.7, color=COL[k], label=f'{LAB[k]} (n = {n_k})'); a.text(i, cs[k] * 100 + 2, f'{cs[k] * 100:.0f} %', ha='center', fontsize=6)
a.set_xticks(range(len(ks)), ks); a.set_ylim(0, 110); a.set_ylabel('Near HS cloud centre (%)'); a.set_title('f  Paths through the seismic clouds', loc='left')
a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.3), fontsize=5.5)

fig.savefig(OUT + '.png', dpi=250, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight')
print('null median range', null.min().round(3), np.percentile(null, 95).round(3), 'p95 summary', round(S['S2']['null_p95'], 3))
