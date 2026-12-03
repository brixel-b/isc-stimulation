"""Q2 figure from q2_connectivity.csv / q2_direct_indirect.csv (post-hoc; see q2_connectivity_v9.py)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BLU, ORG, INK2, BLK = '#257de0', '#f47230', '#6b6b6b', '#1a1a1a'
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
D = pd.read_csv('out/concept_campaign/q2_connectivity.csv'); P = pd.read_csv('out/concept_campaign/q2_direct_indirect.csv')
fig, ax = plt.subplots(1, 4, figsize=(8.4, 2.4), gridspec_kw=dict(wspace=0.55))
for a, (k, lab) in zip(ax[:3], (('bb_len', 'backbone length (m)\n(segments with ≥ 1 % of injected volume)'), ('paths_mean', 'distinct backbone paths per interval pair\n(mean over 36 pairs; 0 = not connected)'), ('stim_share', 'share of flow through\nstimulated segments'))):
    for x0, key, c in ((0, 'v9', BLU), (2, 'C1', ORG)):
        pre, post = D[f'{key}_{k}_pre'], D[f'{key}_{k}_post']
        for u, v in zip(pre, post): a.plot([x0, x0 + 1], [u, v], color=c, alpha=0.25, lw=0.6)
        a.plot([x0, x0 + 1], [pre.median(), post.median()], 'o-', color=c, lw=1.6, ms=3.5)
        a.text(x0 + 0.5, a.get_ylim()[1] if False else max(pre.max(), post.max()), f'{int((post > pre).sum())}/24 up', ha='center', fontsize=5.8, color=c, va='bottom')
    a.set_xticks([0, 1, 2, 3]); a.set_xticklabels(['pre', 'post\nv9', 'pre', 'post\nC1'], fontsize=6); a.set_ylabel(lab, fontsize=6.3)
Q = P[P.direct_pre.notna() & np.isfinite(P.dlogD)]; a = ax[3]
d, i = Q[Q.direct_pre == True].dlogD, Q[Q.direct_pre == False].dlogD
bp = a.boxplot([d, i], widths=0.5, showfliers=False, patch_artist=True, medianprops=dict(color=BLK))
for b in bp['boxes']: b.set_facecolor('#d6e6f8'); b.set_edgecolor(BLU)
a.set_xticks([1, 2]); a.set_xticklabels([f'direct\n(n {len(d)})', f'indirect\n(n {len(i)})'], fontsize=6); a.set_ylabel('Δlog D per interval pair\nand realisation (v9)', fontsize=6.3); a.axhline(0, color='0.85', lw=0.5)
a.set_title('min-resistance path crosses\nstimulated segments?', fontsize=6.3)
for a, t in zip(ax, 'abcd'): a.text(-0.35, 1.04, t, transform=a.transAxes, fontweight='bold', fontsize=9)
fig.text(0.5, -0.12, 'post-hoc; held-out realisations 27–50; thin lines = individual realisations; v9 = real zones, C1 = misplaced zone; (d) fitted interval pairs only (coverage applies)', ha='center', fontsize=5.8, color=INK2)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/q2_connectivity.{e}', dpi=250, bbox_inches='tight')
