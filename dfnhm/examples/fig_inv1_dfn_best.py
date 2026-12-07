"""INV1 stage 1: the DFN of one realisation coloured by transmissivity, v11 vs calibrated (display only, not a selection for inference).
  python fig_inv1_dfn_best.py SEED RESULT_DIR   -> figures_out/inv1_dfn_r{SEED}[_k].png/.pdf"""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import inv1_core as I
sd = int(sys.argv[1]); SRC = sys.argv[2]
best = min((json.load(open(f)) for f in glob.glob(os.path.join(SRC, f'main1_r{sd}_*.json'))), key=lambda r: r['cost'])
fw = I.Forward(sd); import kinematic as K, sitesec as Z
net = fw.m.net; x = np.array(best['x'])
def logT(mT, mS, tun):
    b, _ = fw.properties(mT, mS, tun); return np.log10(K.b_to_T(b, fw.m.fluid))
L0 = logT(np.zeros(I.NE), np.zeros(I.NE), 0.0); L1 = logT(x[:I.NE], x[I.NE:2 * I.NE], x[2 * I.NE])
bh = np.zeros(len(L0), bool); bh[np.unique(fw.u['sid'][fw.u['bh']])] = True
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
P = np.stack([net.nodes[net.seg_i], net.nodes[net.seg_j]], 1)[~bh]
vmin, vmax = np.percentile(np.r_[L0[~bh], L1[~bh]], [2, 99.5])
fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.5), sharey=True); fig.subplots_adjust(bottom=0.27, top=0.86, wspace=0.08, left=0.07, right=0.99)
NM = lambda k: k[:4].upper() + '.' + k[4:].upper()
for a, Lg, tt in ((ax[0], L0, 'a  v11 (before inversion)'), (ax[1], L1, f'b  INV1 stage 1, realisation {sd}'), (ax[2], L1 - L0, 'c  change, INV1 - v11')):
    v = Lg[~bh]; d = a is ax[2]; ref = L1[~bh]; o = np.argsort(np.abs(v) if d else v); w = 0.25 + 1.4 * np.clip((ref - vmin) / (vmax - vmin), 0, 1)
    lc_ = LineCollection(P[o], array=v[o], cmap='RdBu_r' if d else 'viridis', norm=plt.Normalize(-2, 2) if d else plt.Normalize(vmin, vmax), linewidths=w[o]); a.add_collection(lc_)
    if d: lcd = lc_
    else: lc = lc_
    for t in Z.TUN: t = t + Z.SHIFT; a.plot(t[:, 0], t[:, 1], color='0.4', lw=2.5, solid_capstyle='butt')
    for k in Z.IVS:
        p = net.nodes[net.wells[k]]; a.plot(*p, 'o', ms=3.2, mfc='w' if k.startswith('prp') else '#d62728', mec='k', mew=0.5, zorder=5)
        if k in ('inj1p1', 'inj1p4', 'inj2p4', 'prp1p2'): a.annotate(NM(k), p, xytext=(4, -6) if k == 'inj2p4' else (4, -2), textcoords='offset points', fontsize=4.5)
    a.set_aspect('equal'); a.set_xlim(15, 70); a.set_ylim(15, 80); a.set_title(tt, fontsize=6.5, loc='left'); a.tick_params(labelsize=6); a.set_xlabel('m', fontsize=6, labelpad=1)
ax[0].set_ylabel('m', fontsize=7)
p0, p1, p2 = ax[0].get_position(), ax[1].get_position(), ax[2].get_position()
cb = fig.colorbar(lc, cax=fig.add_axes([p0.x0 + 0.03, 0.09, p1.x1 - p0.x0 - 0.06, 0.025]), orientation='horizontal'); cb.set_label('log$_{10}$ T of model fractures (m$^2$/s; 2D-section equivalent)', fontsize=6); cb.ax.tick_params(labelsize=5.5)
cb2 = fig.colorbar(lcd, cax=fig.add_axes([p2.x0 + 0.02, 0.09, p2.width - 0.04, 0.025]), orientation='horizontal'); cb2.set_label('$\\Delta$log$_{10}$ T', fontsize=6); cb2.ax.tick_params(labelsize=5.5)
fig.text(0.5, 0.96, f'red: INJ intervals, white: PRP intervals (held-out pairs); grey: tunnels. Best start, cost {best["cost"]:.0f}; display only, not a selection', fontsize=5, ha='center')
u = fw.u; vis = (u['mid'][:, 0] > 16) & (u['mid'][:, 0] < 68) & (u['mid'][:, 1] > 16) & (u['mid'][:, 1] < 78)
for e in range(6):
    c = np.where((fw.el == e) & vis)[0]
    if len(c): q = u['mid'][c[np.argmax(u['mid'][c, 0])]]; ax[2].annotate(I.ELEM[e], q, xytext=(-2, 3), textcoords='offset points', fontsize=4.5, ha='right', color='k')
stem = os.path.join(HERE, 'figures_out', f'inv1_dfn_r{sd}'); k = 1
while os.path.exists(stem + '.png'): u = fw.u; vis = (u['mid'][:, 0] > 16) & (u['mid'][:, 0] < 68) & (u['mid'][:, 1] > 16) & (u['mid'][:, 1] < 78)
for e in range(6):
    c = np.where((fw.el == e) & vis)[0]
    if len(c): q = u['mid'][c[np.argmax(u['mid'][c, 0])]]; ax[2].annotate(I.ELEM[e], q, xytext=(-2, 3), textcoords='offset points', fontsize=4.5, ha='right', color='k')
stem = os.path.join(HERE, 'figures_out', f'inv1_dfn_r{sd}_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=300, bbox_inches='tight')
print('written', stem + '.png', 'median logT change', np.median(L1[~bh] - L0[~bh]))
