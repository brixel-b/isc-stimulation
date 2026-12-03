import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os
"""Main-text Figure 4: site-specific DFN mechanism. a-c backbone pre/post/change (seed 20, openings at catalogue events);
d model vs field dlogD per link (88 networks); e median link dlogS, dlogT, dlogD along the sequence."""
import os, glob, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from scipy.stats import spearmanr
os.environ.update(BC='edge', SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1', BG='1', TSTRUCT='m14', M14_SHIFT='4.0', DSCALE='1', HS1Z='', R_INT='0.5', LINE='1', SS_M='1e-7', RATE_FAC='4', OPEN_MODE='patch',
                  TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', SEG_RULES='1', MATCH_SRC_DP='0', FIT_PROTO='v13', SITE_TAG=os.environ.get('SITE_TAG', '_v9_test'), LAM=os.environ.get('LAM', '5'))   # PROTOCOL v9 (M14 network, held-out seeds)
import sitesec as Z, kinematic as K, concept_campaign as cc
from plot_backbones import backbone, segs
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
SD = None; OR = '#d1651f'; BL = '#257de0'; GR = '#4a8a3a'
P = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D_v12.csv'); KEYS = list(zip(P.source, P.obs)); U = P.usable.values.astype(bool)   # v7: link table v12, usable links only
fD, fS, fT = (np.where(U, np.log10(P[a + '1'] / P[a + '0']).values, np.nan) for a in ('D', 'S', 'T'))
import re
R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{cc.OUT}/site{os.environ.get('SITE_TAG', '_v3')}_parts/patch_[0-9]*.pkl')}
seeds = sorted(R); NS = len(seeds)
def _rms(s):
    L0, L1 = R[s]['links0'], R[s]['snaps']['HS1']['links']; e = [np.log10(L1[k][1] / L0[k][1]) - fD[j] for j, k in enumerate(KEYS) if L0[k][0] and L1[k][0] and U[j]]
    return np.sqrt(np.mean(np.square(e))) if len(e) >= 10 else np.inf
SD = int(os.environ.get('SD', min(seeds, key=_rms)))
def chg(s, h, i):
    L0, L1 = R[s]['links0'], R[s]['snaps'][h]['links']
    return np.array([np.log10(L1[k][i] / L0[k][i]) if L0[k][0] and L1[k][0] and L0[k][i] > 0 and L1[k][i] > 0 else np.nan for k in KEYS])
fig = plt.figure(figsize=(7.1, 5.6))
gs = fig.add_gridspec(2, 6, height_ratios=[1.0, 0.95], hspace=0.42, wspace=0.9, left=0.075, right=0.985, top=0.955, bottom=0.08)
axm = [fig.add_subplot(gs[0, 2 * i:2 * i + 2]) for i in range(3)]; axd = fig.add_subplot(gs[1, 0:3]); axe = fig.add_subplot(gs[1, 3:6])
# ---- a-c
S = Z.setup(SD); net = S['model'].net; fl = S['model'].fluid; bz = S['bz']
_dl, _ = Z.v8_solve(S); bz = Z.v8_apply(S, _dl, 'real')   # v8: patch openings solved from the pulse tests
b0, _ = Z.insitu(S, S['bz']); b1, _ = Z.insitu(S, bz); src = list(Z.INJ.values())
bb0, i0 = backbone(S['model'], b0, src); bb1, i1 = backbone(S['model'], b1, src); dlt = np.log10(K.b_to_T(b1, fl) / K.b_to_T(b0, fl))
W = np.array([net.nodes[net.wells[w]] for w in Z.IVS]); Pp = np.array([net.nodes[net.wells[w]] for w in src]); c = W.mean(0) + np.array([1.5, 0]); half = 17
cm = plt.get_cmap('viridis'); lens = []
for col, a in enumerate(axm):
    a.add_collection(LineCollection(segs(net, np.ones(len(net.seg_i), bool)), colors='0.88', lw=0.3, zorder=0))
    a.add_collection(LineCollection(segs(net, S['core']), colors='0.62', lw=0.8, zorder=1))
    if col < 2:
        bb, it = (bb0, i0) if col == 0 else (bb1, i1); v = np.log10(np.maximum(it[bb], 1e-2)); o = np.argsort(v)
        lc = LineCollection(segs(net, bb)[o], array=v[o], cmap=cm, norm=plt.Normalize(-2, 0), lw=0.5 + 2.0 * (v[o] + 2) / 2, zorder=3); a.add_collection(lc)
        lens.append(net.seg_len[bb].sum())
    else:
        keep, new, lost = bb0 & bb1, bb1 & ~bb0, bb0 & ~bb1
        a.add_collection(LineCollection(segs(net, (dlt > 0.05) & ~bb0 & ~bb1), colors='#f6c7a3', lw=0.7, zorder=1))
        a.add_collection(LineCollection(segs(net, (dlt < -0.05) & ~bb0 & ~bb1), colors='#b5cfee', lw=0.7, zorder=1))
        a.add_collection(LineCollection(segs(net, keep), colors='0.35', lw=0.9, zorder=2))
        a.add_collection(LineCollection(segs(net, new), colors=OR, lw=1.8, zorder=3)); a.add_collection(LineCollection(segs(net, lost), colors=BL, lw=1.8, zorder=3))
        for h, e in Z.EV.items():
            if len(e): a.scatter(*e.T, s=1.2, color='k', alpha=0.18, lw=0, zorder=2)
        hs = [plt.Line2D([], [], color='0.35', lw=1), plt.Line2D([], [], color=OR, lw=1.8), plt.Line2D([], [], color=BL, lw=1.8),
              plt.Line2D([], [], color='#f6c7a3', lw=1.2), plt.Line2D([], [], color='#b5cfee', lw=1.2), plt.Line2D([], [], marker='.', ls='none', color='0.4')]
        a.legend(hs, [f'kept ({net.seg_len[keep].sum():.0f} m)', f'joined ({net.seg_len[new].sum():.0f} m)', f'left ({net.seg_len[lost].sum():.0f} m)', 'opened, off backbone', 'closed, off backbone', 'events (±3 m)'],
                 fontsize=5.3, loc='upper left', bbox_to_anchor=(-0.02, -0.01), ncol=2, frameon=False, handlelength=1.4, borderpad=0.2, labelspacing=0.2, columnspacing=0.8)
    a.plot(W[:, 0], W[:, 1], 'o', ms=2.6, mfc='white', mec='k', mew=0.6, zorder=5); a.plot(Pp[:, 0], Pp[:, 1], '*', ms=7, color='#ffd23f', mec='k', mew=0.5, zorder=6)
    a.set_xlim(c[0] - half, c[0] + half); a.set_ylim(c[1] - half, c[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    if col == 0: a.plot([c[0] - half + 1.5, c[0] - half + 6.5], [c[1] + half - 2] * 2, 'k', lw=1.5); a.text(c[0] - half + 4, c[1] + half - 3.3, '5 m', ha='center', va='top', fontsize=6)
axm[0].set_title(f'a  Before stimulation ({lens[0]:.0f} m)\n    steady-flow paths, one realisation', loc='left', fontsize=7.5, weight='bold')
axm[1].set_title(f'b  After HS2→HS1 ({lens[1]:.0f} m)\n    path length is definition-dependent', loc='left', fontsize=7.5, weight='bold')
axm[2].set_title('c  Change\n    (ensemble: see Q2b)', loc='left', fontsize=7.5, weight='bold')
cax = axm[1].inset_axes([0.05, -0.07, 0.5, 0.035]); cb = fig.colorbar(lc, cax=cax, orientation='horizontal'); cb.set_ticks([-2, -1, 0]); cb.set_ticklabels(['1%', '10%', '100%'])
cb.ax.tick_params(labelsize=5.5, length=2); cb.set_label('share of injected flow', fontsize=5.5, labelpad=1)
# ---- d
A = np.array([chg(s, 'HS1', 1) for s in seeds])[:, U]; med = np.nanmedian(A, 0); fD_u = fD[U]; lo, hi = np.nanpercentile(A, [25, 75], 0); ok = np.isfinite(med); few = ok & (np.sum(np.isfinite(A), 0) < 5); many = ok & ~few
r, p = spearmanr(med[ok], fD_u[ok]); r5, p5 = spearmanr(med[many], fD_u[many])
axd.errorbar(fD_u[many], med[many], yerr=[med[many] - lo[many], hi[many] - med[many]], fmt='o', ms=3.5, color=OR, mec='white', mew=0.4, elinewidth=0.6, ecolor='#e9a77b', capsize=0, label='fitted in ≥ 5 realisations')
axd.plot(fD_u[few], med[few], 'o', ms=3.5, mfc='white', mec=OR, mew=0.8, label='fitted in 1–4 realisations (not reliable)'); axd.legend(fontsize=5.6, loc='lower right', frameon=False)
lim = [-0.75, 2.0]; axd.plot(lim, lim, 'k--', lw=0.8); axd.text(1.33, 1.2, '1:1', fontsize=6.5)
axd.axhline(0, color='0.85', lw=0.6, zorder=0); axd.axvline(0, color='0.85', lw=0.6, zorder=0)
axd.set_xlim(-0.75, 1.5); axd.set_ylim(-0.5, 2.0); axd.set_xlabel('field Δlog D (Theis, pre → post)'); axd.set_ylabel('model Δlog D (median, IQR)')
axd.text(0.03, 0.97, f'{NS} realisations; Spearman ρ, pairs with ≥ 5 fitted realisations:\n{r5:+.2f} (p = {p5:.2f}, {many.sum()} pairs); all {ok.sum()} pairs: {r:+.2f} (p = {p:.2f})\nmean: model {np.nanmean(A):+.2f}, field {np.nanmean(fD_u):+.2f}', transform=axd.transAxes, va='top', fontsize=6.3)
axd.set_title('d  Diffusivity change per interval pair', loc='left', fontsize=7.5, weight='bold')
# ---- e
x = np.arange(7); lab = ['pre'] + Z.ORDER
for i, nm, col, fv, mk, fx in ((1, 'Δlog D', OR, np.nanmedian(fD), 'D', 6.4), (3, 'Δlog T', GR, np.nanmedian(fT), '^', 6.68), (2, 'Δlog S_app', BL, np.nanmedian(fS), 'v', 6.54)):
    v = np.array([[0, 0, 0]] + [np.nanpercentile([np.nanmedian(chg(s, h, i)[U]) for s in seeds], [25, 50, 75]) for h in Z.ORDER])
    axe.fill_between(x, v[:, 0], v[:, 2], color=col, alpha=0.13, lw=0); axe.plot(x, v[:, 1], 'o-', color=col, lw=1.4, ms=3, label=f'model {nm}')
    axe.plot(fx, fv, mk, color=col, mec='k', mew=0.5, ms=6, label=f'field {nm}')
axe.axhline(0, color='0.75', lw=0.6); axe.set_xticks(x); axe.set_xticklabels(lab); axe.set_xlim(-0.3, 6.95)
axe.set_ylabel('median log change on usable interval pairs'); axe.legend(fontsize=5.6, ncol=2, loc='upper left', handlelength=1.6, columnspacing=0.8, frameon=False)
axe.set_title('e  Path through the six stimulations', loc='left', fontsize=7.5, weight='bold')
for a in (axd, axe):
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
fig.savefig(str(_ROOT / "figures_out") + f'/fig4_dfn{os.environ.get('SITE_TAG', '_v3')}.pdf'); fig.savefig(str(_ROOT / "figures_out") + f'/fig4_dfn{os.environ.get('SITE_TAG', '_v3')}.png', dpi=300)
print('seed', SD, 'rho', round(r, 2), p, 'n', ok.sum())
