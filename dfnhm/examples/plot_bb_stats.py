import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import wilcoxon
INK, INK2, BLU, ORG, GRY = '#222222', '#6b6b6b', '#257de0', '#f47230', '0.55'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.frameon': False, 'legend.fontsize': 6})
E = pd.read_csv('out/concept_campaign/bbstats_events.csv', index_col=0); Rr = pd.read_csv('out/concept_campaign/bbstats_events_rot.csv', index_col=0); s = E.index.intersection(Rr.index); E, Rr = E.loc[s], Rr.loc[s]
fig, ax = plt.subplots(1, 4, figsize=(7.2, 2.4), layout='constrained')
def paired(a, key, lab, fmt='{:+.0f}'):
    dE = E['post_' + key] - E['pre_' + key]; dR = Rr['post_' + key] - Rr['pre_' + key]; p = wilcoxon(dE, dR)[1]
    parts = a.violinplot([dR, dE], positions=[0, 1], showextrema=False, widths=0.75)
    for b, c in zip(parts['bodies'], (GRY, BLU)): b.set_facecolor(c); b.set_alpha(0.35); b.set_edgecolor('none')
    for x, d, c in ((0, dR, GRY), (1, dE, BLU)):
        a.plot(x + np.random.default_rng(0).uniform(-0.12, 0.12, len(d)), d, 'o', ms=1.6, color=c, alpha=0.6); a.plot([x - 0.22, x + 0.22], [np.median(d)] * 2, color=INK, lw=1.2)
    a.axhline(0, color='0.8', lw=0.6, zorder=0); a.set_xticks([0, 1]); a.set_xticklabels(['rotated\n(null)', 'real\nevents']); a.set_ylabel(lab)
    a.text(0.55, 1.01, f'paired p = {p:.1g}', transform=a.transAxes, ha='center', va='bottom', fontsize=6, color=INK2)
a = ax[0]
for x, (df, c, n) in enumerate(((E, BLU, 'real'), (Rr, GRY, 'rotated'))): pass
cats = ['f_core', 'f_dz', 'f_bg']; cols = ['#8c7b66', '#cdbfa8', '#e8e3db']; names = ['fault core', 'damage zone', 'background']
X = [('pre', E, 'pre'), ('post\nreal', E, 'post'), ('post\nrotated', Rr, 'post')]
for i, (lab, df, st) in enumerate(X):
    bot = 0
    for k, c, nm in zip(cats, cols, names):
        v = df[f'{st}_{k}'].median(); a.bar(i, v, bottom=bot, color=c, edgecolor=INK2, lw=0.4, width=0.65, label=nm if i == 0 else None); bot += v
a.set_xticks(range(3)); a.set_xticklabels([x[0] for x in X], fontsize=6.5); a.set_ylabel('share of backbone length (median)'); a.set_ylim(0, 1.2); a.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
a.legend(loc='upper right', bbox_to_anchor=(1.08, 1.03), ncol=3, fontsize=5.3, handlelength=0.9, columnspacing=0.5, handletextpad=0.3); a.set_title('a.', loc='left', fontsize=8, weight='bold')
paired(ax[1], 'loops', 'Δ independent loops'); ax[1].set_title('b.', loc='left', fontsize=8, weight='bold')
paired(ax[2], 'CI', 'Δ flow-spreading index'); ax[2].set_title('c.', loc='left', fontsize=8, weight='bold')
paired(ax[3], 'L', 'Δ backbone length (m)'); ax[3].set_title('d.', loc='left', fontsize=8, weight='bold')
for a in ax:
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
fig.savefig(str(_ROOT / "figures_out") + '/backbone_stats.pdf'); fig.savefig(str(_ROOT / "figures_out") + '/backbone_stats.png', dpi=300)
for k in ('loops', 'CI', 'L', 'f_core', 'f_bg'):
    dE = E['post_' + k] - E['pre_' + k]; dR = Rr['post_' + k] - Rr['pre_' + k]; print(k, 'real', round(dE.median(), 3), 'rot', round(dR.median(), 3), 'paired p', round(wilcoxon(dE, dR)[1], 4))
