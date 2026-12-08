"""TT1 figure (descriptive): fastest diffusive path (black) over the ADJ1 early-time (t_mid) sensitivity, winner and left-behind pairs,
pre and post, one realisation.  python fig_tt1.py [SEED] -> figures_out/tt1_paths_r{SEED}[_k].png/.pdf"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, 'figures_out')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import SymLogNorm
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7})
SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 35
Z = np.load(os.path.join(HERE, 'out', 'adj1', f'adj1_r{SEED}.npz')); T = np.load(os.path.join(HERE, 'out', 'tt1', f'tt1_r{SEED}.npz'))
xy = Z['nodes']; seg = np.stack([xy[Z['seg_i']], xy[Z['seg_j']]], 1); W = {w.split(':')[0]: int(w.split(':')[1]) for w in Z['wells']}
PAIRS = [(('inj1p1', 'inj2p3'), 'winner: INJ1.P1 $\\rightarrow$ INJ2.P3'), (('inj2p4', 'prp1p2'), 'left behind: INJ2.P4 $\\rightarrow$ PRP1.P2')]
Ks = [Z[f'{st}|{p[0]}|{p[1]}|tmid|KT'].astype(float) for p, _ in PAIRS for st in ('pre', 'post')]; vmax = max(np.abs(k).max() for k in Ks); lin = vmax * 1e-3
norm = SymLogNorm(linthresh=lin, vmin=-vmax, vmax=vmax, base=10)
pts = np.vstack([xy[W[p[0]]] for p, _ in PAIRS] + [xy[W[p[1]]] for p, _ in PAIRS]); lo, hi = pts.min(0) - 12, pts.max(0) + 12
fig, ax = plt.subplots(2, 2, figsize=(7.0, 6.8), gridspec_kw=dict(hspace=0.22, wspace=0.05, right=0.9))
for i, (p, title) in enumerate(PAIRS):
    for j, st in enumerate(('pre', 'post')):
        a = ax[i, j]; K = Z[f'{st}|{p[0]}|{p[1]}|tmid|KT'].astype(float); path = T[f'{st}|{p[0]}|{p[1]}|path']; tau = float(T[f'{st}|{p[0]}|{p[1]}|tau'])
        a.add_collection(LineCollection(seg, colors='0.87', lw=0.25, zorder=0))
        o = np.argsort(np.abs(K)); sel = o[np.abs(K[o]) > lin]
        lc = LineCollection(seg[sel], cmap='RdBu_r', norm=norm, lw=0.4 + 2.2 * (np.abs(K[sel]) / vmax) ** 0.5, zorder=1); lc.set_array(K[sel]); a.add_collection(lc)
        a.add_collection(LineCollection(seg[path], colors='k', lw=0.9, zorder=2))
        a.plot(*xy[W[p[0]]], 'v', color='k', ms=5, zorder=3); a.plot(*xy[W[p[1]]], 'o', color='k', mfc='w', ms=5, zorder=3)
        for w, n in W.items():
            if w not in p: a.plot(*xy[n], '.', color='0.5', ms=2, zorder=3)
        Ws = np.abs(K[path]).sum() / np.abs(K).sum(); Kp = np.clip(K, 0, None); Wp = Kp[path].sum() / Kp.sum()
        a.set_xlim(lo[0], hi[0]); a.set_ylim(lo[1], hi[1]); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        a.set_title(f'{"abcd"[2 * i + j]}  {title}\n{st}-stimulation, $\\tau$ = {tau:.0f} s$^{{1/2}}$; path holds {100 * Wp:.0f} % of (+), {100 * Ws:.0f} % of all |K|', fontsize=6.0, loc='left')
cax = fig.add_axes([0.97, 0.3, 0.018, 0.4]); cb = fig.colorbar(lc, cax=cax); cb.set_label('d log10 $\\Delta p_{obs}(t_{mid})$ / d log10 T', fontsize=6.5); cb.ax.tick_params(labelsize=5.5)
fig.text(0.46, 0.065, f'Realisation {SEED}, INV1 states. Black: fastest diffusive path (min $\\Sigma L/\\sqrt{{T/S}}$). Colours: adjoint sensitivity at the middle of the fit window\n'
         '(red: raising T raises the observed pressure; blue: lowers it, i.e. leakage branches).', fontsize=5.6, ha='center')
s = os.path.join(FIG, f'tt1_paths_r{SEED}'); k = 1
while os.path.exists(s + '.png'): s = os.path.join(FIG, f'tt1_paths_r{SEED}_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{s}.{e}', dpi=250, bbox_inches='tight')
print('written', s)
