"""Option 1 (pre-registered 4 Dec 2026 14:10): interval-pair dlog S_app maps in the figS_seismicity_hydraulics view plane:
(a) field, 23 usable pairs, with stimulation events; (b) v9 targeted zones, median over realisations; (c) v9 control (other fault zone).
Pairs fitted in >= 5 realisations solid, 1-4 faint, 0 left out. The six injection intervals with R50 = 5 m and R10 = 13 m of the
stimulation rule in place of the aperture rings; fault-core traces. Reads pattern_field_pairs.csv and the v9 parts."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import json, glob, re, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
OUT = 'out/concept_campaign'; INK, INK2 = '#222222', '#6b6b6b'
plt.rcParams.update({'font.size': 7.5, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2})
G = json.load(open(_ROOT / 'dfnhm' / 'field' / 'site_geom.json')); XY = {k: np.array(v) for k, v in G['intervals'].items()}
c0, Vt = np.array(G['c0']), np.array(G['Vt']); pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
IC = pd.read_csv(_ROOT / 'data' / 'ISC_interval_coordinates.csv'); IC['bh'] = IC.interval.str.split('.').str[0]; IC = IC[(IC.kind == 'monitoring') & IC.bh.isin(['INJ1', 'INJ2', 'PRP1', 'PRP2', 'PRP3'])]
INJ = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1')
FU = pd.read_csv(f'{OUT}/pattern_field_pairs.csv')
SCM = LinearSegmentedColormap.from_list('dS', ['#0b3b7a', '#3a86d6', '#a9cdf0', '#ececec', '#e6b98a', '#b5782e', '#6b3d0f']); NRM = TwoSlopeNorm(0, -1.0, 1.0)
def model_med(tag, mode):
    v = {}
    for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl'):
        R = pickle.load(open(f, 'rb'))
        for _, l in FU.iterrows():
            a, b = R['links0'].get((l.source, l.obs)), R['snaps']['HS1']['links'].get((l.source, l.obs))
            if a is None or b is None or not (a[0] and b[0]) or not np.all(np.isfinite([a[2], b[2]])) or min(a[2], b[2]) <= 0: continue
            v.setdefault((l.source, l.obs), []).append(np.log10(b[2] / a[2]))
    return {k: (float(np.median(x)), len(x)) for k, x in v.items()}
def base(ax, events):
    for bh, g in IC.groupby('bh'):
        P = pr(np.r_[g[['x_top', 'y_top', 'z_top']].values, g[['x_bot', 'y_bot', 'z_bot']].values]); i = np.argsort(P[:, 1])
        ax.plot(P[i[[0, -1]], 0], P[i[[0, -1]], 1], c='#c8c8c8', lw=0.9, zorder=1); ax.text(P[i[0], 0], P[i[0], 1] - 0.8, bh, ha='center', va='top', fontsize=6, color='#8a8a8a')
    for n, f in G['faults'].items():
        c, t = np.array(f['c']), np.array(f['t']); A, B = c + f['smin'] * t, c + f['smax'] * t
        ax.plot([A[0], B[0]], [A[1], B[1]], c='#7a5a3a', lw=0.6, ls=(0, (6, 3)), alpha=0.7, zorder=1)
    if events:
        for h, e in G['events'].items():
            e = np.array(e)
            if len(e): ax.scatter(e[:, 0], e[:, 1], s=1.2, c='#8e6bb0', alpha=0.25, lw=0, zorder=1)
    for h, iv in INJ.items():
        p = XY[iv]
        ax.add_patch(plt.Circle(p, 5, fc='#f3d9a4', ec='#c58a1a', lw=0.5, alpha=0.35, zorder=0.5))
        ax.text(p[0] + 0.6, p[1] + 0.6, h, fontsize=5.8, color='#9a6a10', zorder=6)
    ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
def pairs(ax, vals):
    for (a, b), (v, n) in sorted(vals.items(), key=lambda kv: -abs(kv[1][0])):
        if n == 0: continue
        A, B = XY[a], XY[b]; ax.plot([A[0], B[0]], [A[1], B[1]], c=SCM(NRM(np.clip(v, -1, 1))), lw=2.2 if n >= 5 else 1.0, alpha=1.0 if n >= 5 else 0.45, zorder=3, solid_capstyle='round')
    ks = {k for kv in vals for k in kv}
    for k in ks: ax.scatter(*XY[k], s=10, c='white', edgecolor=INK, lw=0.6, zorder=5)
field = {(l.source, l.obs): (l.dS, 99) for _, l in FU.iterrows()}
MT, MC = model_med('_v9_test', 'patch'), model_med('_v9_testC1', 'patch_mis')
fig, ax = plt.subplots(1, 3, figsize=(7.48, 4.0), constrained_layout=True)
for a, (vals, ttl, ev) in zip(ax, ((field, f'field: {len(field)} usable interval pairs', True),
                                    (MT, f'v9, targeted zones: {sum(n >= 5 for _, n in MT.values())} pairs in ≥ 5 realisations', False),
                                    (MC, f'v9, control (other fault zone): {sum(n >= 5 for _, n in MC.values())} in ≥ 5', False))):
    base(a, ev); pairs(a, vals); a.set_title(ttl, fontsize=7, loc='left', color=INK)
    allp = np.array([XY[k] for k in XY]); a.set_xlim(allp[:, 0].min() - 8, allp[:, 0].max() + 8); a.set_ylim(allp[:, 1].min() - 8, allp[:, 1].max() + 6)
for a_, l_ in zip(ax, 'abc'): a_.annotate(l_ + '.', xy=(0, 1), xycoords='axes fraction', xytext=(-14, 6), textcoords='offset points', fontweight='bold', fontsize=9)
ax[0].plot([XY['inj1p1'][0] - 6, XY['inj1p1'][0] - 1], [ax[0].get_ylim()[0] + 2] * 2, c=INK, lw=1.2); ax[0].text(XY['inj1p1'][0] - 3.5, ax[0].get_ylim()[0] + 2.4, '5 m', ha='center', fontsize=6)
sm = plt.cm.ScalarMappable(cmap=SCM, norm=NRM); cb = fig.colorbar(sm, ax=ax, orientation='horizontal', fraction=0.04, aspect=40, pad=0.02)
cb.set_label('interval-pair Δlog S_app, after HS1 (blue: lower S_app = better path connectivity)', fontsize=7)
h = [Line2D([], [], c='#f3d9a4', lw=0, marker='o', ms=7, mec='#c58a1a', mew=0.5), Line2D([], [], c='#7a5a3a', lw=0.6, ls=(0, (6, 3))),
     Line2D([], [], c='#3a86d6', lw=2.2), Line2D([], [], c='#3a86d6', lw=1.0, alpha=0.45), Line2D([], [], c='#8e6bb0', lw=0, marker='o', ms=2)]
fig.legend(h, ['stimulated area (R50 = 5 m) at each injection interval', 'fault-core trace', 'v9: fitted in ≥ 5 realisations', 'v9: 1–4 realisations', 'events (field)'],
           loc='outside upper center', ncol=5, fontsize=6, frameon=False)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/pattern_field_v9_maps.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
