"""Boundary and initial conditions of the site DFN, shown on one synthetic realisation (27, pre-stimulation): v9 (BC edge) vs v11 (BC tunnel).
Colour: in-situ segment transmissivity T = b^3/12mu (log10, m^2/s per unit height... model units of the solver); Dirichlet (dp = 0) nodes in black;
tunnels in grey; field sources (constant-rate injection tests) and monitoring intervals marked. Initial condition of every test: dp = 0 everywhere.
usage: python3 fig_bc_ic_v9_v11.py extract v9|v11 ; python3 fig_bc_ic_v9_v11.py plot <out stem>"""
import os, sys, json, pickle
SEED = 27; TMP = '/tmp/bcic_{}.pkl'
if sys.argv[1] == 'extract':
    M = sys.argv[2]; C = json.load(open('v9_best_config.json')); env = {**C['network_env'], **C['stimulation_env'], 'TAG': '_bcic'}
    if M == 'v11': env.update(BC='tunnel', TUN_BUF='1.5', M14_SHIFT='3.0', RATE_FAC=str(20 / 10.0), LINE='0')
    os.environ.update(env); sys.argv = ['x']
    import numpy as np, sitesec as Z
    S = Z.setup(SEED); m = S['model']; net = m.net; b, s = Z.insitu(S, S['bz']); T = b ** 3 / (12 * m.fluid.mu)
    lab = np.zeros(len(T), int); lab[S['fz']] = 1; lab[S['bh']] = 3
    import concept_model as CM
    out = dict(P=net.nodes, i=net.seg_i, j=net.seg_j, T=T, lab=lab, dir=np.asarray(net.outer_nodes), XY={k: tuple(Z.XY[k]) for k in Z.IVS},
               tun=[t + Z.SHIFT for t in Z.TUN], wells={k: int(net.wells[k]) for k in net.wells if k in Z.IVS}, env=env, BC=Z.BC)
    pickle.dump(out, open(TMP.format(M), 'wb')); print(M, 'segments', len(T), 'Dirichlet nodes', len(out['dir']))
    sys.exit()
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
plt.rcParams.update({'font.size': 7, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.8, 'axes.edgecolor': '#8a8a8a'})
D = {m: pickle.load(open(TMP.format(m), 'rb')) for m in ('v9', 'v11')}
SRC = ['inj1p1', 'inj1p4', 'inj2p4', 'inj2p5', 'prp1p1', 'prp1p2', 'prp1p3']
LAB = lambda k: f'{k[:3].upper()}{k[3]}.{k[5]}'
allT = np.log10(np.concatenate([d['T'][d['lab'] != 3] for d in D.values()])); vmin, vmax = np.percentile(allT, [2, 99.5])
cmap = plt.get_cmap('viridis'); nrm = plt.Normalize(vmin, vmax)
fig, axs = plt.subplots(1, 2, figsize=(180 / 25.4, 98 / 25.4)); fig.subplots_adjust(left=0.02, right=0.9, top=0.86, bottom=0.08, wspace=0.05)
TITLE = {'v9': 'v9: p fixed on the section edge', 'v11': 'v11: p fixed at the tunnels, edge no-flow'}
for a, (mname, d) in zip(axs, D.items()):
    P = d['P']; seg = np.stack([P[d['i']], P[d['j']]], 1); lt = np.log10(d['T']); o = np.argsort(lt)
    fr = d['lab'][o] != 3
    a.add_collection(LineCollection(seg[o][fr], colors=cmap(nrm(lt[o][fr])), linewidths=np.where(d['lab'][o][fr] == 1, 0.9, 0.45), zorder=1))
    a.add_collection(LineCollection(seg[d['lab'] == 3], colors='#d62728', linewidths=0.9, zorder=2))
    a.add_collection(LineCollection(d['tun'], colors='0.45', linewidths=1.3, zorder=4, capstyle='round'))
    Q = P[d['dir']]; a.plot(Q[:, 0], Q[:, 1], 'o', ms=1.1, c='k', mew=0, zorder=3)
    for k, xy in d['XY'].items():
        src = k in SRC; a.plot(*xy, marker='*' if src else 'o', ms=6 if src else 3.2, mfc='#1f77b4' if src else 'white', mec='k', mew=0.5, zorder=5)
    lo, hi = P.min(0), P.max(0); a.set_xlim(lo[0] - 2, hi[0] + 2); a.set_ylim(lo[1] - 2, hi[1] + 2); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    for sp in a.spines.values(): sp.set_visible(False)
    a.set_title(TITLE[mname], fontsize=7.5)
    env = d['env']; H = 20 / float(env['RATE_FAC'])
    a.text(0.02, 0.02, f"M14 shift +{float(env['M14_SHIFT']):.1f}, slab H = {H:.0f} m, {'line' if env['LINE'] == '1' else 'point'} source\n{len(d['dir'])} nodes at p = p0", transform=a.transAxes, fontsize=5.8, va='bottom',
           bbox=dict(fc='white', ec='none', alpha=0.8, pad=1.5))
x0, y0 = axs[0].get_xlim()[0], axs[0].get_ylim()[0]; axs[0].plot([x0 + 3, x0 + 23], [y0 + 13] * 2, c='k', lw=1.2); axs[0].text(x0 + 13, y0 + 14, '20 m', ha='center', fontsize=6)
for a, l in zip(axs, 'ab'): a.text(-0.02, 1.02, l + '.', transform=a.transAxes, fontweight='bold', fontsize=9)
cax = fig.add_axes([0.915, 0.2, 0.012, 0.55]); cb = fig.colorbar(plt.cm.ScalarMappable(norm=nrm, cmap=cmap), cax=cax); cb.set_label('log T, in situ, pre-stimulation', fontsize=6.5); cb.ax.tick_params(labelsize=6)
from matplotlib.lines import Line2D as L
from matplotlib.patches import Patch
h = [L([], [], ls='', marker='*', ms=6, mfc='#1f77b4', mec='k', mew=0.5), L([], [], ls='', marker='o', ms=3.2, mfc='white', mec='k', mew=0.5), L([], [], c='#d62728', lw=0.9),
     L([], [], ls='', marker='o', ms=2.5, c='k'), L([], [], c='0.45', lw=1.3)]
fig.legend(h, ['source interval (constant-rate test)', 'monitoring interval', 'borehole (line source, v9)', 'fixed-pressure node (Δp = 0)', 'GTS tunnel wall (drained in v11 only)'], ncol=5, loc='upper center', fontsize=5.8, frameon=False, handlelength=1.4, columnspacing=1.0)
fig.text(0.02, 0.02, 'Initial condition of every test: Δp = 0 everywhere (ambient pressure); apertures from in-situ stress, interval T conditioned to the pulse tests. All other boundaries: no flow.', fontsize=5.8, color='0.25')
fig.savefig(sys.argv[2] + '.png', dpi=300); fig.savefig(sys.argv[2] + '.pdf')
