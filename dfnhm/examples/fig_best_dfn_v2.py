"""Best Phase 2b networks per model (3 lowest held-out RMS), coloured by best-fit log T. DESCRIPTIVE.
Input out/best_dfn/{mb,v15}.npz (best_dfn_extract.py). Writes figures_out/p2b_best_dfn.png (asserts it does not exist).
v2: window extended upwards to include the tunnel; colour scale to -4 (15 % of segments were above -5); boreholes not drawn
(point-source mode: no borehole segments in the network)."""
import os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H, 'figures_out', 'p2b_best_dfn_v2.png'); assert not os.path.exists(OUT)
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 9})
LAB = {'mb': 'M-B (corrected v13)', 'v15': 'v15 (log-conditioned)'}; COL = {'mb': '#8e44ad', 'v15': '#2a6fdb'}
fig, axs = plt.subplots(2, 3, figsize=(13, 10.4)); norm = matplotlib.colors.Normalize(-11, -4); cmap = plt.cm.viridis
for i, m in enumerate(LAB):
    d = np.load(os.path.join(H, 'out', 'best_dfn', f'{m}.npz'), allow_pickle=True); iv = d['iv_xy']; c = 0.5 * (iv.min(0) + iv.max(0)); W = 19
    for j, sd in enumerate(d['best']):
        ax = axs[i, j]; k = f'r{sd}'; seg, lt = d[f'{k}|seg'], d[f'{k}|logT']; fa, se, bh = d[f'{k}|fault'], d[f'{k}|sealed'], d[f'{k}|bh']
        mid = seg.mean(1); win = (np.abs(mid[:, 0] - c[0]) <= W + 2) & (mid[:, 1] >= c[1] - W - 2) & (mid[:, 1] <= c[1] + W + 14)
        imp = lt < -12.5                                      # v15 sealed fractures are impermeable (T 1e-15)
        ax.add_collection(LineCollection(seg[win & imp & ~bh], colors='#c8c8c8', lw=0.5))
        o = win & ~imp & ~fa & ~bh; ax.add_collection(LineCollection(seg[o], colors=cmap(norm(lt[o])), lw=0.9))
        o = win & ~imp & fa & ~bh; ax.add_collection(LineCollection(seg[o], colors=cmap(norm(lt[o])), lw=2.6))
        ax.add_collection(LineCollection(seg[win & bh], colors='black', lw=1.2))
        for t in d['tunnel']: ax.plot(np.asarray(t)[:, 0], np.asarray(t)[:, 1], color='#555555', lw=3, solid_capstyle='round')
        ax.scatter(iv[:, 0], iv[:, 1], s=14, facecolor='white', edgecolor='black', lw=0.8, zorder=5)
        for n, p in zip(d['iv_names'], iv):
            if n.endswith(('p1', 'p4')) or n in ('prp1p2', 'prp3p2', 'prp2p2'): ax.text(p[0] + 0.5, p[1] + 0.4, n.upper(), fontsize=5.8, color='#222222', zorder=6)
        rf, rh = d[f'{k}|rms']; ax.set_xlim(c[0] - W, c[0] + W); ax.set_ylim(c[1] - W, c[1] + W + 12); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"{'abcdef'[3 * i + j]}  {LAB[m]}, network {sd}\nheld-out RMS {rh:.2f}, fitted {rf:.2f}", loc='left', color=COL[m])
        if i == 1 and j == 0: ax.plot([c[0] - W + 2, c[0] - W + 12], [c[1] - W + 2] * 2, color='black', lw=2); ax.text(c[0] - W + 7, c[1] - W + 3, '10 m', ha='center', fontsize=7)
sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap); cax = fig.add_axes([0.92, 0.3, 0.012, 0.4]); cb = fig.colorbar(sm, cax=cax); cb.set_label('best-fit log T (m²/s)'); cb.outline.set_visible(False)
fig.text(0.01, 0.015, 'Thick = fault cores; light grey = sealed (impermeable in v15); dark grey = tunnel (drained, 1.5 m buffer); circles = packed intervals (point sources). '
         'Networks ranked by held-out RMS (only two v15 networks are below 1.5). 2D modelling section, 38 × 50 m window.', fontsize=7.5, color='#444444')
fig.suptitle('Best Phase 2b networks (lowest held-out misfit) with their best-fit transmissivity', x=0.01, ha='left', fontweight='bold', fontsize=11)
fig.subplots_adjust(left=0.01, right=0.9, top=0.92, bottom=0.04, wspace=0.04, hspace=0.12); fig.savefig(OUT, dpi=200); print('saved', OUT)
