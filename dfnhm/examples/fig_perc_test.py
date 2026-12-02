import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
BLU, GRY, INK, INK2, BLK = '#257de0', '0.6', '#222222', '#6b6b6b', '#1a1a1a'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK, 'legend.frameon': False})
df = pd.read_csv('out/concept_campaign/perc_concept_merged.csv'); t = '-8'; V = ['sparse', 'short', 'baseline', 'long', 'dense']
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw=dict(wspace=0.45))
a = ax[0]
for i, v in enumerate(V):
    for dx, mode, col in ((-0.17, 'events', BLU), (0.17, 'events_rot', GRY)):
        d = df[(df['var'] == v) & (df['mode'] == mode)]; x = 100 * (d['pfrac_post_-9'] - d['pfrac_pre_-9'])
        a.boxplot(x, positions=[i + dx], widths=0.3, patch_artist=True, showfliers=False, boxprops=dict(facecolor=col, color=col, alpha=0.85), medianprops=dict(color=BLK), whiskerprops=dict(color=col), capprops=dict(color=col))
a.axhline(0, color='0.85', lw=0.6); a.set_ylabel('change in conductive\nfraction of fracture length (%)'); a.set_xticks(range(5)); a.set_xticklabels(V, fontsize=6.5, rotation=30)
b = ax[1]
for i, v in enumerate(V):
    for dx, mode, col in ((-0.12, 'events', BLU), (0.12, 'events_rot', GRY)):
        d = df[(df['var'] == v) & (df['mode'] == mode)]; m0, m1 = d[f'ivgroup_pre_{t}'].median(), d[f'ivgroup_post_{t}'].median()
        b.annotate('', xy=(i + dx, m1), xytext=(i + dx, m0), arrowprops=dict(arrowstyle='->', color=col, lw=1.6)); b.scatter(i + dx, m0, s=14, facecolor='white', edgecolor=col, zorder=3)
b.set_ylabel('intervals in largest\nconnected group (of 17)'); b.set_xticks(range(5)); b.set_xticklabels(V, fontsize=6.5, rotation=30); b.set_ylim(0, 13)
b.plot([], [], color=BLU, label='catalogue events'); b.plot([], [], color=GRY, label='rotated (null)'); b.legend(fontsize=6, loc='lower right')
c = ax[2]; e = df[df['mode'] == 'events']; x = e[f'ivgroup_post_{t}'] - e[f'ivgroup_pre_{t}']
c.scatter(x + np.random.default_rng(0).uniform(-0.15, 0.15, len(x)), e.dlogD, s=9, color=BLU, lw=0, alpha=0.8); r, p = spearmanr(x, e.dlogD)
c.axhline(0, color='0.85', lw=0.6); c.set_xlabel('intervals newly linked'); c.set_ylabel('network Δlog D'); c.text(0.03, 0.97, f'ρ = {r:+.2f}, p < 0.001\n80 networks', transform=c.transAxes, va='top', fontsize=6.5, color=INK2)
for q, lab in zip(ax, 'abc'):
    for s_ in ('top', 'right'): q.spines[s_].set_visible(False)
    q.text(-0.32, 1.04, lab + '.', transform=q.transAxes, fontweight='bold', fontsize=9)
for ext in ('png', 'pdf'): fig.savefig(str(_ROOT / "figures_out") + f'/perc_test.{ext}', dpi=300, bbox_inches='tight')
