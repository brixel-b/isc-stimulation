"""v9 figure: (a) lambda calibration curves (calibration seeds) for main and sensitivities vs field dlogD; (b) post-hoc backbone diagnostic (held-out seeds 27-50)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import json, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BLK, BLU, ORG, GRN, INK2 = '#1a1a1a', '#257de0', '#f47230', '#2f9e5b', '#6b6b6b'
plt.rcParams.update({'font.size': 7.5, 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False})
O = 'out/concept_campaign'; fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw=dict(wspace=0.4))
a = ax[0]; a.axhspan(0.278, 0.578, color='0.9', lw=0); a.axhline(0.427, color=BLK, ls='--', lw=0.8)
for f, nm, c, ls in (('v9_v9', 'v9 main (seeds 3–26)', BLU, '-'), ('v9_v9s_noND', 'trend without ND (3–10)', GRN, '-'), ('v9_v9s_sig10', 'σ = 1.0 (3–10)', GRN, '--'), ('v9_v9s_sig25', 'σ = 2.5 (3–10)', GRN, ':')):
    J = json.load(open(f'{O}/{f}_choice.json')); g = {int(k): v for k, v in J['lam_grid'].items()}; l = sorted(g)
    a.plot(l, [g[k] for k in l], 'o' + ls, color=c, ms=2.5, lw=1, label=f"{nm}: λ = {J['lam']} m"); a.plot(J['lam'], g[J['lam']], 'o', ms=6, mfc='none', mec=c)
a.set_xlabel('decay length λ (m)'); a.set_ylabel('mean Δlog D, usable interval pairs\n(median of calibration realisations)'); a.legend(fontsize=6, loc='upper left'); a.set_ylim(0.1, 0.6)
a.text(5.9, 0.44, 'field ± 95 % CI', ha='right', fontsize=6)
B = pd.read_csv(f'{O}/v9_backbone.csv'); a = ax[1]
a.scatter(B['v9_share_0.01'], B.D_v9, s=12, color=BLU, edgecolor='white', lw=0.3, label='targeted zones'); a.scatter(B['C1_share_0.01'], B.D_C1, s=12, color=ORG, edgecolor='white', lw=0.3, label='control: other fault zone')
for x, y in zip(np.c_[B['v9_share_0.01'], B['C1_share_0.01']], np.c_[B.D_v9, B.D_C1]): a.plot(x, y, color='0.85', lw=0.4, zorder=0)
a.axhline(0.427, color=BLK, ls='--', lw=0.8); a.set_xlabel('share of added aperture on the backbone\n(segments carrying ≥ 1 % of injected volume)'); a.set_ylabel('mean Δlog D per realisation'); a.legend(fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=2)
a.set_title('post-hoc; held-out realisations 27–50; grey lines join the same realisation', fontsize=6, color=INK2)
for a, t in zip(ax, 'ab'): a.text(-0.2, 1.03, t, transform=a.transAxes, fontweight='bold', fontsize=9)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/v9_lambda_backbone.{e}', dpi=250, bbox_inches='tight')
