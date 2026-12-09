"""FS3 figure (descriptive of frozen fs3 results + one illustrative source recomputed with the frozen code).
a: predicted (first-order, dissipation-weighted) vs actual dlogG(20 m), v12, coloured by bottleneck relocation.
b: PRE dissipation share w_i around INJ1.P4, v12 seed 35 (+-11 m, 5 m ring).  c: contribution w_i * dlogT_i.
d: nonlinear remainder vs |dlogG| (post-hoc caveat: remainder scales with change size).
python fig_fs3_2.py -> figures_out/fs3_fig_2 (c on symmetric-log scale so distributed contributions are visible).{png,pdf}"""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, SymLogNorm
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); OUTF = 'figures_out/fs3_fig_2'
assert not os.path.exists(OUTF + '.png') and not os.path.exists(OUTF + '.pdf')
import fs3_dissipation as FS
SEED, SRC, Z = 35, 'inj1p4', 11.0
cap = {}
FS.analyse = lambda *a: cap.update(zip(('tag', 'seed', 'net', 'TL', 'lTip', 'mid', 'X', 'core', 'L'), a)) or []
FS.run_v12(SEED)
net, TL, X, L, mid = cap['net'], cap['TL'], cap['X'], cap['L'], cap['mid']
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
s0 = int(net.wells[SRC]); comp = np.zeros(n, bool); mm = lab[si] == lab[s0]; comp[np.r_[si[mm], sj[mm]]] = True
far = np.hypot(*(X - X[s0]).T) >= FS.R0
G0, w = FS.radial(n, si, sj, L, 10 ** TL['pre'], s0, comp, far); G1, _ = FS.radial(n, si, sj, L, 10 ** TL['post'], s0, comp, far)
dT = TL['post'] - TL['pre']; con = w * dT
D = pd.read_csv('figures_out/fs3_summary_rows.csv'); V = D[D.model == 'v12']
chk = V[(V.seed == SEED) & (V.k == SRC)].iloc[0]
assert abs(chk.dlogG - np.log10(G1 / G0)) < 1e-6 and abs(chk.dlogG_lin - con.sum()) < 1e-6, 'recompute != frozen'

C1, C2, GR = '#257de0', '#f47230', '#8a8a8a'
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': GR, 'axes.linewidth': 0.7, 'xtick.color': '#444', 'ytick.color': '#444'})
fig, ax = plt.subplots(2, 2, figsize=(7.2, 7.6)); a, b, c, d = ax.ravel()
for A in ax.ravel(): A.set_box_aspect(1)
for rel, col, lb in ((False, C1, 'bottleneck stays'), (True, C2, 'bottleneck relocates')):
    q = V[V.relocated == rel]; a.scatter(q.dlogG_lin, q.dlogG, s=6, c=col, alpha=0.5, lw=0, label=f'{lb} (n={len(q)})')
lim = [min(V.dlogG.min(), V.dlogG_lin.min()) - 0.1, max(V.dlogG.max(), V.dlogG_lin.max()) + 0.1]
a.plot(lim, lim, c='#444', lw=0.8, ls='--'); a.set_xlim(lim); a.set_ylim(lim)
a.scatter([chk.dlogG_lin], [chk.dlogG], s=40, facecolor='none', edgecolor='k', lw=1)
a.set_xlabel(r'predicted $\Delta\log G_{lin}=\sum_i w_i\,\Delta\log T_i$'); a.set_ylabel(r'actual $\Delta\log G$ (radial, R = 20 m)')
a.legend(frameon=False, loc='upper left', fontsize=7); a.set_title('a  first-order prediction (v12, 24 seeds)', loc='left', fontsize=8)
v = (np.abs(mid - X[s0]) <= Z + 2).all(1) & mm
segs = np.stack([X[si[v]] - X[s0], X[sj[v]] - X[s0]], 1)
for A, val, cm, nm, tt in ((b, w[v], 'Blues', LogNorm(1e-5, max(w[v].max(), 1e-3)), r'b  dissipation share $w_i$ (PRE)'),
                           (c, con[v], 'RdBu_r', SymLogNorm(1e-4, vmin=-0.3, vmax=0.3, base=10), r'c  contribution $w_i\,\Delta\log T_i$ (symlog)')):
    A.add_collection(LineCollection(segs, colors='#e2e2e2', lw=0.4))
    o = np.argsort(np.abs(val)); keep = np.abs(val[o]) > 1e-5
    lc = LineCollection(segs[o][keep], array=np.clip(val[o][keep], -0.3, 0.3) if cm == 'RdBu_r' else np.maximum(val[o][keep], 1e-5), cmap=cm, norm=nm, lw=1.1)
    A.add_collection(lc); fig.colorbar(lc, ax=A, fraction=0.046, pad=0.03, shrink=0.8)
    A.add_patch(plt.Circle((0, 0), 5, fill=False, ls=':', ec='#444', lw=0.8)); A.plot(0, 0, 'k^', ms=5)
    A.set_xlim(-Z, Z); A.set_ylim(-Z, Z); A.set_xticks([]); A.set_yticks([]); A.set_title(tt, loc='left', fontsize=8)
    A.plot([-Z + 1, -Z + 6], [-Z + 1] * 2, 'k', lw=1.5); A.text(-Z + 3.5, -Z + 1.6, '5 m', ha='center', fontsize=7)
for rel, col in ((False, C1), (True, C2)):
    q = V[V.relocated == rel]; d.scatter(q.dlogG.abs(), q.NL, s=6, c=col, alpha=0.5, lw=0)
d.set_xlabel(r'$|\Delta\log G|$'); d.set_ylabel(r'remainder $|\Delta\log G-\Delta\log G_{lin}|$')
d.set_title('d  remainder scales with change size', loc='left', fontsize=8)
fig.text(0.02, 0.012,
         f'a: Spearman ρ = 0.92 [0.91, 0.94], dashed 1:1; circle = INJ1.P4, seed {SEED}. b–c: same source, ±{Z:.0f} m, dotted ring 5 m; '
         f'{chk.local_share5:.0%} of |contribution| within 5 m.\n'
         f'b–c: Σ contribution = {con.sum():.2f} vs actual {chk.dlogG:.2f}. d (post-hoc, descriptive): relative remainder not larger when the '
         'bottleneck relocates in v12 (medians 0.22 vs 0.25).', fontsize=6.5, va='bottom', wrap=True)
fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig(OUTF + '.png', dpi=250); fig.savefig(OUTF + '.pdf'); print('written', OUTF)
