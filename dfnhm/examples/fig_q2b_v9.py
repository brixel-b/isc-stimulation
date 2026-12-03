"""Q2b figure (post-hoc): community-aligned backbone and flow channelling (see q2b_backbone_v9.py)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BLU, ORG, INK2, BLK = '#257de0', '#f47230', '#6b6b6b', '#1a1a1a'
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
D = pd.read_csv('out/concept_campaign/q2b_backbone.csv'); D = D[~D.skipped.astype(bool)]
B1, B2 = D[D.problem.str.startswith('B1')], D[D.problem.str.startswith('B2')]
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.4), gridspec_kw=dict(wspace=0.5))
def box(a, data, labels, cols, yl, ref=None):
    bp = a.boxplot(data, widths=0.5, showfliers=False, patch_artist=True, medianprops=dict(color=BLK))
    for b, c in zip(bp['boxes'], cols): b.set_facecolor(c + '33'); b.set_edgecolor(c)
    for k, (d, c) in enumerate(zip(data, cols)): a.scatter(np.full(len(d), k + 1) + np.random.default_rng(k).uniform(-0.12, 0.12, len(d)), d, s=4, color=c, alpha=0.5, lw=0)
    a.set_xticks(range(1, len(data) + 1)); a.set_xticklabels(labels, fontsize=6); a.set_ylabel(yl, fontsize=6.3)
    if ref is not None: a.axhline(ref, color='0.8', lw=0.6)
pc = lambda G, k: ((G[f'{k}_post'] - G[f'{k}_pre']) / G[f'{k}_pre'] * 100).values
box(ax[0], [np.log10(B1[B1.model == m].Qin_post / B1[B1.model == m].Qin_pre) for m in ('v9', 'C1')], ['targeted\nzones', 'control:\nother zone'], [BLU, ORG],
    'Δlog section flow (unit head drop)\n= Δlog equivalent permeability (B1)', 0)
box(ax[1], [pc(B1[B1.model == 'v9'], 'dQ_P21'), pc(B1[B1.model == 'C1'], 'dQ_P21'), pc(B2[B2.model == 'v9'], 'dQ_P21'), pc(B2[B2.model == 'C1'], 'dQ_P21')],
    ['B1\ntargeted', 'B1\ncontrol', 'B2\ntargeted', 'B2\ncontrol'], [BLU, ORG, BLU, ORG], 'change in d_Q/P21 (%)\n(> 0: less channelled)', 0)
box(ax[2], [pc(B1[B1.model == 'v9'], 'bb_len'), pc(B1[B1.model == 'C1'], 'bb_len'), pc(B2[B2.model == 'v9'], 'bb_len'), pc(B2[B2.model == 'C1'], 'bb_len')],
    ['B1\ntargeted', 'B1\ncontrol', 'B2\ntargeted', 'B2\ncontrol'], [BLU, ORG, BLU, ORG], 'change in backbone length (%)\n(|q| ≥ 10⁻⁶ Q_in, dead ends removed)', 0)
for a, t in zip(ax, 'abc'): a.text(-0.35, 1.04, t, transform=a.transAxes, fontweight='bold', fontsize=9)
fig.text(0.5, -0.1, 'post-hoc; steady flow; 24 held-out realisations; B1: head drop between opposite faces (x and y); B2: injection at each cross-hole source, head 0 on the boundary; pre vs after HS1', ha='center', fontsize=5.8, color=INK2)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/q2b_backbone.{e}', dpi=250, bbox_inches='tight')
