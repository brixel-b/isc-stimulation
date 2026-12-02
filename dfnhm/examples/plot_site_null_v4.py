import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from site_analyse_v4 import load, arr, fD
BLU, ORG, GRY = '#257de0', '#f47230', '0.55'; INK, INK2 = '#222222', '#6b6b6b'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.frameon': False, 'legend.fontsize': 6})
S = json.load(open(f'out/concept_campaign/site{os.environ.get('SITE_TAG', '_v3')}_summary.json')); B = np.load(f'out/concept_campaign/site{os.environ.get('SITE_TAG', '_v3')}_boot.npy')
RE, RR = load('events'), load('events_rot'); seeds = sorted(set(RE) & set(RR))
x = np.nanmean(arr(RE, seeds, 'HS1', 1), 1); y = np.nanmean(arr(RR, seeds, 'HS1', 1), 1)
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), layout='constrained')
a = ax[0]; bins = np.linspace(-0.35, 0.55, 37)
a.hist(B[0], bins, color=BLU, alpha=0.5, label=f"real event locations ({np.nanmedian(B[0]):.2f})")
a.hist(B[1], bins, histtype='step', color=ORG, lw=1.3, label=f"rotated clouds, null ({np.nanmedian(B[1]):.2f})")
a.axvline(0, color='0.8', lw=0.6); a.set_xlabel('Spearman ρ, model vs field Δlog D per link'); a.set_ylabel('bootstrap resamples')
a.text(0.02, 0.70, f"P(real > null) = {S['P_boot']:.2f}", transform=a.transAxes, va='top', fontsize=6, color=INK2); a.legend(loc='upper right', fontsize=5.8)
a.set_ylim(0, a.get_ylim()[1] * 1.3); a.set_title('a.', loc='left', fontsize=8, weight='bold')
a = ax[1]
for k in range(len(seeds)): a.plot([0, 1], [y[k], x[k]], '-', color='0.82', lw=0.5)
a.plot(np.zeros(len(y)), y, 'o', color=ORG, ms=2.5); a.plot(np.ones(len(x)), x, 'o', color=BLU, ms=2.5)
a.axhline(S['field']['mean_dlogD'], color=INK, ls='--', lw=0.9); a.text(1.12, S['field']['mean_dlogD'], 'field', fontsize=6, va='center', color=INK)
a.set_xticks([0, 1]); a.set_xticklabels(['rotated\n(null)', 'real\nevents']); a.set_xlim(-0.3, 1.35); a.set_ylabel('mean Δlog D on field links, per network')
a.text(0.5, 1.01, f"real larger in {int(np.sum(x > y))} of {len(x)}", transform=a.transAxes, ha='center', va='bottom', fontsize=6, color=INK2); a.set_title('b.', loc='left', fontsize=8, weight='bold')
a = ax[2]; X = np.arange(7); ORD = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
for nm, c, lab in (('events', BLU, 'real events'), ('events_rot', ORG, 'rotated (null)')): a.plot(X, [0] + [S[nm]['path'][h] for h in ORD], 'o-', color=c, ms=3, lw=1.3, label=lab)
a.plot(6.4, S['field']['mean_dlogD'], 'D', color=INK, ms=5, label='field'); a.axhline(0, color='0.85', lw=0.6)
a.set_xticks(X); a.set_xticklabels(['pre'] + ORD, fontsize=6.5); a.set_ylabel('mean Δlog D on field links'); a.legend(loc='upper left', fontsize=5.8); a.set_title('c.', loc='left', fontsize=8, weight='bold')
for q in ax:
    for s_ in ('top', 'right'): q.spines[s_].set_visible(False)
fig.savefig(str(_ROOT / "figures_out") + f'/fig5_null{os.environ.get('SITE_TAG', '_v3')}.pdf'); fig.savefig(str(_ROOT / "figures_out") + f'/fig5_null{os.environ.get('SITE_TAG', '_v3')}.png', dpi=300)
