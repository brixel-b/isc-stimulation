"""FS4 figure (descriptive of frozen fs4 results + one illustrative pair recomputed with the frozen code).
a: overlap prediction vs actual dlog g (cross-hole transfer conductance). b: single-hole-weight (mean of ends) prediction vs actual.
c: cross-hole sensitivity s_i (PRE) for INJ1.P4 -> PRP1.P3, v12 seed 35.  d: single-hole sensitivities (w^s + w^o)/2, same pair.
python fig_fs4_2.py -> figures_out/fs4_fig_2 (v2: g relabelled as inverse steady response Q/dp_obs; footer wrapped).{png,pdf}"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import SymLogNorm, LogNorm
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); OUTF = 'figures_out/fs4_fig_2'
assert not os.path.exists(OUTF + '.png') and not os.path.exists(OUTF + '.pdf')
import fs3_dissipation as FS, fs4_overlap as F4
SEED, SA, SB, Z = 35, 'inj1p4', 'prp1p3', 11.0
cap = {}
FS.analyse = lambda *a: cap.update(zip(('tag', 'seed', 'net', 'TL', 'lTip', 'mid', 'X', 'core', 'L'), a)) or []
FS.run_v12(SEED)
net, TL, X, L, mid = cap['net'], cap['TL'], cap['X'], cap['L'], cap['mid']
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
a_, b_ = int(net.wells[SA]), int(net.wells[SB]); comp = lab == lab[a_]; xm = 0.5 * (X[a_] + X[b_]); d = np.hypot(*(X[a_] - X[b_]))
far = np.hypot(*(X - xm).T) >= d / 2 + 20; C = 10 ** TL['pre'] / L
K = coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr()
hs, ho = F4.green(K, n, comp, far, a_), F4.green(K, n, comp, far, b_)
dhs, dho = hs[si] - hs[sj], ho[si] - ho[sj]; s = C * dhs * dho / hs[b_]; wm = 0.5 * (C * dhs ** 2 / hs[a_] + C * dho ** 2 / ho[b_])
dT = TL['post'] - TL['pre']
D = pd.read_csv('figures_out/fs4_summary_rows.csv'); chk = D[(D.seed == SEED) & (D.source == SA) & (D.obs == SB)].iloc[0]
assert abs(chk.lin_overlap - np.sum(s * dT)) < 1e-6 and abs(chk.lin_mean - np.sum(wm * dT)) < 1e-6, 'recompute != frozen'

C1, C2, GR = '#257de0', '#f47230', '#8a8a8a'
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': GR, 'axes.linewidth': 0.7, 'xtick.color': '#444', 'ytick.color': '#444'})
fig, ax = plt.subplots(2, 2, figsize=(7.2, 7.6)); A1, A2, A3, A4 = ax.ravel()
for A in ax.ravel(): A.set_box_aspect(1)
lim = [min(D.dlog_g.min(), D.lin_overlap.min(), D.lin_mean.min()) - 0.1, max(D.dlog_g.max(), D.lin_overlap.max(), D.lin_mean.max()) + 0.1]
for A, col, c, tt, r in ((A1, C1, 'lin_overlap', r'a  overlap: $\sum_i s_i\,\Delta\log T_i$', 0.79),
                         (A2, C2, 'lin_mean', r'b  single-hole weights: $\sum_i \bar w_i\,\Delta\log T_i$', 0.23)):
    A.scatter(D[c], D.dlog_g, s=6, c=col, alpha=0.45, lw=0); A.plot(lim, lim, c='#444', lw=0.8, ls='--'); A.set_xlim(lim); A.set_ylim(lim)
    A.scatter([chk[c]], [chk.dlog_g], s=40, facecolor='none', edgecolor='k', lw=1)
    A.set_xlabel('predicted change'); A.set_ylabel(r'actual $\Delta\log g$,  $g = Q/\Delta p_{obs}$'); A.set_title(tt, loc='left', fontsize=8)
    A.text(0.97, 0.04, f'ρ = {r:.2f}', transform=A.transAxes, ha='right', fontsize=8)
v = (np.abs(mid - xm) <= Z + 2).all(1) & (lab[si] == lab[a_]); segs = np.stack([X[si[v]] - xm, X[sj[v]] - xm], 1)
for A, val, cm, nm, tt in ((A3, s[v], 'RdBu_r', SymLogNorm(1e-4, vmin=-0.1, vmax=0.1, base=10), r'c  cross-hole sensitivity $s_i$ (overlap)'),
                           (A4, wm[v], 'Blues', LogNorm(1e-5, 1e-1), r'd  single-hole sensitivity $\bar w_i$ (mean of ends)')):
    A.add_collection(LineCollection(segs, colors='#e2e2e2', lw=0.4)); o = np.argsort(np.abs(val)); keep = np.abs(val[o]) > 1e-5
    vv = np.clip(val[o][keep], -0.1, 0.1) if cm == 'RdBu_r' else np.clip(val[o][keep], 1e-5, 1e-1)
    lc = LineCollection(segs[o][keep], array=vv, cmap=cm, norm=nm, lw=1.1); A.add_collection(lc)
    fig.colorbar(lc, ax=A, fraction=0.046, pad=0.03, shrink=0.8)
    for p, mk in ((X[a_] - xm, '^'), (X[b_] - xm, 'o')): A.plot(*p, 'k' + mk, ms=5)
    A.plot(*np.c_[X[a_] - xm, X[b_] - xm], c='k', lw=0.6, ls=':')
    A.set_xlim(-Z, Z); A.set_ylim(-Z, Z); A.set_xticks([]); A.set_yticks([]); A.set_title(tt, loc='left', fontsize=8)
    A.plot([-Z + 1, -Z + 6], [-Z + 1] * 2, 'k', lw=1.5); A.text(-Z + 3.5, -Z + 1.6, '5 m', ha='center', fontsize=7)
fig.text(0.02, 0.012,
         f'a–b: v12, 24 seeds × 36 field pairs (n = {len(D)}); dashed 1:1; circle = INJ1.P4 → PRP1.P3, seed {SEED} '
         f'(actual {chk.dlog_g:.2f}; overlap {chk.lin_overlap:.2f}; single-hole {chk.lin_mean:.2f}). \n'
         'g = Q/Δp_obs: inverse steady cross-hole response (h = 0 at d/2 + 20 m from the pair midpoint). '
         'Opening the source or observation zone raises g; opening the link between them lowers g (more pressure reaches the observation).\n'
         'c–d: same pair, PRE state; ▲ source, ● observation, dotted = straight line; c red = opening raises g, blue = opening lowers g (Σ s_i = 1).',
         fontsize=6.5, va='bottom')
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(OUTF + '.png', dpi=250); fig.savefig(OUTF + '.pdf'); print('written', OUTF)
