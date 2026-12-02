import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os, glob, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
os.environ.update(ALPHA='1e4', SS_M='1e-7', RATE_FAC='1', OPEN_MODE='events')
import sitesec as Z, kinematic as K, concept_campaign as cc
from plot_backbones import segs
INK, INK2, ORG, BLU = '#222222', '#6b6b6b', '#f47230', '#257de0'
plt.rcParams.update({'font.size': 7, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2})
P = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D.csv'); KEYS = list(zip(P.source, P.obs)); fD = np.log10(P.D1 / P.D0).values
R = {}
for f in glob.glob(f'{cc.OUT}/site_L80_a10000_ss1e-07_f1_events_s*.pkl'): R.update(pickle.load(open(f, 'rb')))
B = {}
for f in glob.glob(f'{cc.OUT}/bbstats_events_s*.pkl'): B.update(pickle.load(open(f, 'rb')))
sc = {}
for s in R:
    L0, L1 = R[s]['links0'], R[s]['snaps']['HS1']['links']; e = [np.log10(L1[k][1] / L0[k][1]) - fD[j] for j, k in enumerate(KEYS) if L0[k][0] and L1[k][0]]
    if len(e) >= 15 and s in B: sc[s] = np.sqrt(np.mean(np.square(e)))
order = sorted(sc, key=sc.get); pick = [order[int(q * (len(order) - 1))] for q in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)]
fig, axs = plt.subplots(6, 3, figsize=(7.2, 14.4), layout='constrained'); cm = plt.get_cmap('viridis')
for row, sd in enumerate(pick):
    S = Z.setup(sd); net = S['model'].net; fl = S['model'].fluid; bz = S['bz']
    for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
    b0, _ = Z.insitu(S, S['bz']); b1, _ = Z.insitu(S, bz); dlt = np.log10(K.b_to_T(b1, fl) / K.b_to_T(b0, fl)); n = len(net.seg_i)
    bb0 = np.unpackbits(B[sd]['masks'][0])[:n].astype(bool); bb1 = np.unpackbits(B[sd]['masks'][1])[:n].astype(bool); i0 = np.zeros(n); i1 = np.zeros(n); i0[bb0] = B[sd]['i'][0]; i1[bb1] = B[sd]['i'][1]
    W = np.array([net.nodes[net.wells[w]] for w in Z.IVS]); Pp = np.array([net.nodes[net.wells[w]] for w in Z.INJ.values()]); c = W.mean(0) + [1.5, 0]; half = 17
    for col in range(3):
        a = axs[row, col]
        a.add_collection(LineCollection(segs(net, np.ones(n, bool)), colors='0.9', lw=0.25)); a.add_collection(LineCollection(segs(net, S['core']), colors='0.65', lw=0.7))
        if col < 2:
            bb, it = (bb0, i0) if col == 0 else (bb1, i1); v = np.log10(np.maximum(it[bb], 1e-2)); o = np.argsort(v)
            lc = LineCollection(segs(net, bb)[o], array=v[o], cmap=cm, norm=plt.Normalize(-2, 0), lw=0.4 + 1.6 * (v[o] + 2) / 2); a.add_collection(lc)
            a.set_title(f"{'pre' if col == 0 else 'post'}  {net.seg_len[bb].sum():.0f} m, {B[sd]['pre' if col == 0 else 'post']['loops']} loops", loc='left', fontsize=6.5)
        else:
            keep, new, lost = bb0 & bb1, bb1 & ~bb0, bb0 & ~bb1
            a.add_collection(LineCollection(segs(net, (dlt > 0.05) & ~bb0 & ~bb1), colors='#f9cfb2', lw=0.6)); a.add_collection(LineCollection(segs(net, (dlt < -0.05) & ~bb0 & ~bb1), colors='#bcd5f1', lw=0.6))
            a.add_collection(LineCollection(segs(net, keep), colors='0.4', lw=0.7)); a.add_collection(LineCollection(segs(net, new), colors=ORG, lw=1.5)); a.add_collection(LineCollection(segs(net, lost), colors=BLU, lw=1.5))
            for e in Z.EV.values():
                if len(e): a.scatter(*e.T, s=0.6, color='k', alpha=0.15, lw=0)
            a.set_title(f"change  +{net.seg_len[new].sum():.0f} / −{net.seg_len[lost].sum():.0f} m, overlap {B[sd]['chg']['jaccard']:.2f}", loc='left', fontsize=6.5)
        a.plot(W[:, 0], W[:, 1], 'o', ms=2, mfc='white', mec='k', mew=0.5); a.plot(Pp[:, 0], Pp[:, 1], '*', ms=5.5, color='#ffd23f', mec='k', mew=0.4)
        a.set_xlim(c[0] - half, c[0] + half); a.set_ylim(c[1] - half, c[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    axs[row, 0].set_ylabel(f'network {sd}\nlink-fit rank {order.index(sd) + 1}/{len(order)}', fontsize=6.5)
cb = fig.colorbar(lc, ax=axs[:, :2], location='bottom', shrink=0.45, pad=0.01, aspect=35); cb.set_ticks([-2, -1, 0]); cb.set_ticklabels(['1%', '10%', '100%']); cb.set_label('share of injected flow', fontsize=6.5); cb.ax.tick_params(labelsize=6)
h = [plt.Line2D([], [], color='0.4', lw=1), plt.Line2D([], [], color=ORG, lw=1.6), plt.Line2D([], [], color=BLU, lw=1.6), plt.Line2D([], [], color='#f9cfb2', lw=1.3), plt.Line2D([], [], color='#bcd5f1', lw=1.3), plt.Line2D([], [], marker='.', color='0.4', ls='none')]
axs[-1, 2].legend(h, ['kept', 'joined', 'left', 'opened, off backbone', 'closed, off backbone', 'events'], loc='upper center', bbox_to_anchor=(0.5, -0.03), ncol=2, fontsize=6, frameon=False)
fig.savefig(str(_ROOT / "figures_out") + '/backbones_6x3.pdf'); fig.savefig(str(_ROOT / "figures_out") + '/backbones_6x3.png', dpi=250)
print('picked', pick, [round(sc[s], 2) for s in pick])
