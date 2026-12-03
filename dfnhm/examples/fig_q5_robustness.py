"""Q5 supplementary figure: robustness of the connectivity results (post-hoc; Q2c/Q2d/verification, logged 3 Dec 2026).
(a) d_Q/P21 change (B1) for the main model, sensitivity variants and the mechanism test; (b) section permeability change (B1) per network family;
(c) d_Q/P21 change (B1) per family; (d) d_Q verification: computed vs analytical."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BLU, ORG, INK2, BLK, GRY = '#257de0', '#f47230', '#6b6b6b', '#1a1a1a', '#9a9a9a'
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
O = 'out/concept_campaign'
def load(c):
    D = pd.read_csv(f'{O}/q2c_{c}.csv'); return D[(D.eps == 1e-6) & D.problem.str.startswith('B1') & ~D.skipped.astype(bool)]
def ch(D, m, k):
    G = D[D.model == m]; return np.log10(G[f'{k}_post'] / G[f'{k}_pre']) if k == 'Qin' else (G[f'{k}_post'] - G[f'{k}_pre']) / G[f'{k}_pre'] * 100
def pts(a, x, v, c, label=None):
    q = np.nanpercentile(v, [16, 50, 84]); a.errorbar([x], [q[1]], yerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt='o', color=c, ms=4, capsize=1.5, elinewidth=0.8, label=label)
fig, ax = plt.subplots(1, 4, figsize=(9.6, 2.7), gridspec_kw=dict(wspace=0.45, width_ratios=[1.3, 1, 1, 0.9]))
cases = [('main', 'main model'), ('noND', 'trend without ND'), ('sig10', 'σ = 1.0'), ('sig25', 'σ = 2.5'), ('nocontrast', 'no core contrast\n(mechanism test)')]
for j, (c, nm) in enumerate(cases):
    D = load(c); pts(ax[0], j - 0.12, ch(D, 'v9', 'dQ_P21'), BLU, 'targeted zones' if j == 0 else None); pts(ax[0], j + 0.12, ch(D, 'C1', 'dQ_P21'), ORG, 'control: other fault zone' if j == 0 else None)
ax[0].set_xticks(range(len(cases))); ax[0].set_xticklabels([n for _, n in cases], rotation=40, ha='right', fontsize=6); ax[0].axhline(0, color='0.85', lw=0.6)
ax[0].set_ylabel('change in d_Q/P21 (%), B1\n(> 0: less channelled)'); ax[0].legend(fontsize=5.8, frameon=False, loc='upper right')
fams = [('main', 'baseline'), ('fam_sparse', 'sparse'), ('fam_dense', 'dense'), ('fam_short', 'short'), ('fam_long', 'long')]
for j, (c, nm) in enumerate(fams):
    D = load(c)
    for a, k in ((ax[1], 'Qin'), (ax[2], 'dQ_P21')): pts(a, j - 0.12, ch(D, 'v9', k), BLU); pts(a, j + 0.12, ch(D, 'C1', k), ORG)
for a, yl in ((ax[1], 'Δlog section permeability, B1'), (ax[2], 'change in d_Q/P21 (%), B1')):
    a.set_xticks(range(len(fams))); a.set_xticklabels([n for _, n in fams], rotation=40, ha='right', fontsize=6); a.axhline(0, color='0.85', lw=0.6); a.set_ylabel(yl); a.set_title('network families', fontsize=6.5, color=INK2)
V = pd.read_csv(f'{O}/verify_dQ_benchmarks.csv'); V = V[~V.test.str.contains(r'Q_f')]
a = ax[3]; a.plot([0, 1.05], [0, 1.05], color='0.8', lw=0.6); a.scatter(V.expected, V.computed, s=14, color=BLK, zorder=3)
a.set_xlabel('analytical d_Q/P21'); a.set_ylabel('computed d_Q/P21'); a.set_xlim(0, 1.05); a.set_ylim(0, 1.05); a.set_title(f'verification: {len(V)} cases', fontsize=6.5, color=INK2)
for a, t in zip(ax, 'abcd'): a.text(-0.3, 1.04, t, transform=a.transAxes, fontweight='bold', fontsize=9)
fig.text(0.5, -0.2, 'post-hoc; steady flow, head drop between opposite faces (B1); points: median, bars: 16–84 % of realisations × directions; families not recalibrated', ha='center', fontsize=5.8, color=INK2)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/q5_robustness.{e}', dpi=250, bbox_inches='tight')
