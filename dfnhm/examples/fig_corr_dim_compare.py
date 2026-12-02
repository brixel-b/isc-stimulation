"""Figure: D2 of the ISC seismicity vs the model DFNs vs Brixel et al. (2020b) d_f = 2.23 (from the cross-hole connectivity exponent).
Comparison in 3D-equivalent terms: a planar section through an isotropic fractal of dimension D (3D) has dimension D - 1 (section rule),
so model 2D-section values are shown +1; projections keep D when D < 2."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7.5, "axes.linewidth": 0.6, "axes.edgecolor": "#5a5a5a", "axes.spines.top": False, "axes.spines.right": False})
S = json.load(open('out/concept_campaign/corr_dim/seismicity.json')); r = np.array(S['r']); rm = np.sqrt(r[1:] * r[:-1])
VARS = ['sparse', 'short', 'baseline', 'long', 'dense']; M = {v: json.load(open(f'out/concept_campaign/corr_dim/{v}.json')) for v in VARS}
SEIS = '#c2185b'; SC = {'all': '#222222', 'HS4': SEIS, 'HS5': '#e57373', 'HS8': '#f8bbd0'}
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw=dict(wspace=0.62, width_ratios=[1, 1.25]))
a = ax[0]
for k, c in SC.items():
    for dim, ls in (('3D', '-'), ('2D section', '--')):
        J = S['sets'][f'{k} {dim}']; lc = np.log10(np.clip(J['C'], 1e-12, None)); sl = np.diff(lc) / np.diff(np.log10(r))
        ok = rm <= 2 * J['fit'][1]; a.semilogx(rm[ok], sl[ok], ls, c=c, lw=1.1, label=f'{k}' if dim == '3D' else None)
a.axvline(0.3, c='#aaaaaa', lw=0.6, ls=':'); a.text(0.31, 2.35, '0.3 m', fontsize=6.3, color='#888888')
a.set(xlabel='r (m)', ylabel='local slope d log C / d log r', ylim=(0, 2.5), xlim=(0.1, 12))
a.legend(title='solid: 3D, dashed: projected', title_fontsize=6.3, fontsize=6.3, frameon=False, loc='lower left', ncol=2)
a.set_title('a. ISC seismicity: scaling over ~1 decade', loc='left', fontsize=8)
b = ax[1]; rows = []
for v in VARS:
    rows.append(('model, generated DFN', M[v]['D2_generated'], 1, '#222222'))
    rows.append(('model, flow network', M[v]['D2_flow_network'], 1, '#1f5fc9'))
lab = ['model DFN, generated', 'model DFN, flow network', 'model, flowing backbone', 'seismicity, all', 'seismicity, HS4', 'seismicity, HS5', 'seismicity, HS8', 'Brixel et al. 2020b\n(flow backbone, d$_f$)']
for i, v in enumerate(VARS):
    for row, key, c in ((0, 'D2_generated', '#222222'), (1, 'D2_flow_network', '#1f5fc9')):
        m, lo, hi = M[v][key]; y = row + (i - 2) * 0.1
        b.plot([lo + 1, hi + 1], [y, y], c=c, lw=0.9); b.plot(m + 1, y, 'o', c=c, ms=3)
BB = {v: json.load(open(f'out/concept_campaign/corr_dim/backbone_{v}.json')) for v in VARS}
for i, v in enumerate(VARS):
    y = 2 + (i - 2) * 0.1
    for f, mk in (('0.1', 'o'), ('0.01', 's')):
        x = BB[v][f]; b.plot([x['p10'] + 1, x['p90'] + 1], [y, y], c='#2e7d32', lw=0.9, alpha=0.6)
        b.plot(x['D2'] + 1, y, mk, ms=3, c='#2e7d32' if f == '0.1' else 'white', mec='#2e7d32')
for i, k in enumerate(['all', 'HS4', 'HS5', 'HS8']):
    J = S['sets'][f'{k} 3D']; P = S['sets'][f'{k} 2D section']
    b.plot(J['D2'], 3 + i - 0.08, 'o', c=SEIS, ms=4); b.plot(P['D2'], 3 + i + 0.12, 'o', mfc='white', mec=SEIS, ms=4)
b.plot(2.23, 7, 'D', c='#2e7d32', ms=5); b.axvline(2.23, c='#2e7d32', lw=0.5, ls=':', zorder=0)
for x, t in ((1, 'line'), (2, 'plane'), (3, 'volume')): b.axvline(x, c='#cccccc', lw=0.6, ls=':', zorder=0); b.text(x, -0.75, t, ha='center', fontsize=6.3, color='#999999')
b.set_yticks(range(len(lab))); b.set_yticklabels(lab, fontsize=6.8); b.invert_yaxis(); b.set_ylim(7.5, -0.9)
b.set(xlim=(0.8, 3.1), xlabel='fractal dimension, 3D-equivalent')
b.set_title('b. comparison (model sections +1; 5 network types)', loc='left', fontsize=8)
h = [plt.Line2D([], [], ls='none', marker='o', c='#2e7d32', ms=3.5, label='backbone ≥ 10% of Q'), plt.Line2D([], [], ls='none', marker='s', mfc='white', mec='#2e7d32', ms=3.5, label='backbone ≥ 1% of Q'),
     plt.Line2D([], [], ls='none', marker='o', c=SEIS, ms=4, label='3D locations'), plt.Line2D([], [], ls='none', marker='o', mfc='white', mec=SEIS, ms=4, label='projected on section')]
b.legend(handles=h, fontsize=6.3, frameon=False, loc='lower right', bbox_to_anchor=(1.02, 0.12))
fig.savefig(str(_ROOT / "figures_out") + '/corr_dim_compare.png', dpi=250, bbox_inches='tight'); fig.savefig(str(_ROOT / "figures_out") + '/corr_dim_compare.pdf', bbox_inches='tight')
