"""Summary figure of the four additional verification checks (reciprocity, realisations, borehole P10, Oda)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7.5, "axes.linewidth": 0.6, "axes.edgecolor": "#5a5a5a", "axes.spines.top": False, "axes.spines.right": False})
INK2 = '#777777'; BLUE, ORNG, FIELD = '#1f5fc9', '#d98c1f', '#7a4a1f'
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.4), gridspec_kw=dict(wspace=0.38, hspace=0.6)); a, b, c, d = ax.ravel()
R = json.load(open('out/concept_campaign/reciprocity_check.json')); rel = np.array([o['rel'] for o in R])
a.hist(np.log10(np.clip(rel, 1e-16, None)), bins=30, color=BLUE, alpha=0.8); a.axvline(np.log10(rel.max()), c='k', lw=0.6, ls='--')
a.text(np.log10(rel.max()) + 0.1, a.get_ylim()[1] * 0.8, f'max {rel.max():.0e}', fontsize=6.5)
a.set(xlabel='log$_{10}$ max |p$_{AB}$ − p$_{BA}$| / max |p$_{AB}$|', ylabel='interval pairs'); a.set_title(f'a. reciprocity, model ({len(rel)} pairs, 3 networks)', loc='left', fontsize=8)
a.text(0.1, 0.62, 'field: response detected both ways\nor neither in 56 of 78 pairs (72%);\nmodel with field protocol: 64%\n→ detection protocol, not physics', transform=a.transAxes, fontsize=6, va='top', color=INK2)
Q = json.load(open('out/concept_campaign/realisations_check.json')); N = Q['N']; r = Q['res']
for key, col, lab in (('real', BLUE, 'real clouds'), ('rot', INK2, 'rotated clouds'), ('diff', ORNG, 'difference')):
    lo, md, hi = np.array([r[str(n)][key] for n in N]).T; b.fill_between(N, lo, hi, color=col, alpha=0.2, lw=0); b.plot(N, md, 'o-', c=col, ms=3, lw=1, label=lab)
b.axhline(0, c='#cccccc', lw=0.6); b.axvline(16, c='#cccccc', lw=0.6, ls=':'); b.text(16.5, -0.1, 'sensitivity ensembles', fontsize=6, color=INK2)
b.set(xlabel='number of networks', ylabel='mean Δlog D (10–90%)', ylim=(-0.12, 0.66)); b.legend(fontsize=6, frameon=False, loc='upper center', ncol=3, bbox_to_anchor=(0.55, 1.02))
b.set_title('b. number of realisations (subsampled from 48)', loc='left', fontsize=8)
VARS = ['sparse', 'short', 'baseline', 'long', 'dense']; P = {v: json.load(open(f'out/concept_campaign/p10_{v}.json'))['boreholes'] for v in VARS}
BH = ['inj1', 'inj2', 'prp1', 'prp2', 'prp3']; VC = dict(zip(VARS, ['#c6dbef', '#9ecae1', BLUE, '#4292c6', '#08306b']))
for i, bh in enumerate(BH):
    c.plot(P['baseline'][bh]['field_P10'], i, 's', c=FIELD, ms=6, zorder=5)
    for j, v in enumerate(VARS):
        lo, md, hi = P[v][bh]['model_P10']; y = i + (j - 2) * 0.12; c.plot([lo, hi], [y, y], c=VC[v], lw=0.9); c.plot(md, y, 'o', c=VC[v], ms=3)
c.set_yticks(range(len(BH))); c.set_yticklabels([x.upper() for x in BH]); c.invert_yaxis(); c.set_xlabel('fractures per metre of borehole, P10')
c.set_title('c. fracture frequency along boreholes', loc='left', fontsize=8)
h = [plt.Line2D([], [], ls='none', marker='s', c=FIELD, ms=5, label='ISC logs')] + [plt.Line2D([], [], ls='none', marker='o', c=VC[v], ms=4, label=v) for v in VARS]
c.legend(handles=h, fontsize=5.8, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=6, handletextpad=0.2, columnspacing=0.6)
O = json.load(open('../benchmarks/oda_check.json'))['power_law']; x = np.array([float(k) for k in O]); md = np.array([O[k]['median'] for k in O])
lo = np.array([O[k]['p10'] for k in O]); hi = np.array([O[k]['p90'] for k in O])
d.fill_between(x, np.clip(lo, 0, None), hi, color=BLUE, alpha=0.2, lw=0); d.plot(x, md, 'o-', c=BLUE, ms=3, lw=1, label='power-law DFN (20 per point)')
d.axhline(1, c='k', lw=0.6, ls='--'); d.text(1.2, 1.03, 'Oda = flow (regular grid: exact, 0.25 = 0.25)', fontsize=6, va='bottom')
d.axvline(1, c='#cccccc', lw=0.6, ls=':'); d.set(xscale='log', xlabel='p / p$_c$', ylabel='K$_{flow}$ / K$_{Oda}$', ylim=(-0.03, 1.15))
d.set_xticks([1, 2, 4, 8]); d.set_xticklabels(['1', '2', '4', '8']); d.legend(fontsize=6, frameon=False, loc='upper left', bbox_to_anchor=(0.0, 0.86))
d.set_title('d. flow-based vs Oda permeability', loc='left', fontsize=8)
fig.savefig(str(_ROOT / "figures_out") + '/verification_checks.png', dpi=250, bbox_inches='tight'); fig.savefig(str(_ROOT / "figures_out") + '/verification_checks.pdf', bbox_inches='tight')
