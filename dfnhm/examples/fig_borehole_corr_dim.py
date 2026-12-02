"""Figure: 1D correlation dimension of fracture positions along the ISC boreholes vs random spacing and vs the model sections."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7.5, "axes.linewidth": 0.6, "axes.edgecolor": "#5a5a5a", "axes.spines.top": False, "axes.spines.right": False})
B = json.load(open('out/concept_campaign/corr_dim/boreholes.json')); r = np.array(B['r']); bh = B['boreholes']
VARS = ['sparse', 'short', 'baseline', 'long', 'dense']; M = {v: json.load(open(f'out/concept_campaign/corr_dim/boreholes_model_{v}.json')) for v in VARS}
FIELD, NULLC, GEN, FLOW = '#7a4a1f', '#9a9a9a', '#222222', '#1f5fc9'
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.7), gridspec_kw=dict(wspace=0.5, width_ratios=[1, 1.15, 1]))
a = ax[0]; p = bh['pooled']
a.loglog(r, p['C'], c=FIELD, lw=1.6, label='ISC logs (572 fractures)'); a.loglog(r, p['C_null'], c=NULLC, lw=1, ls='--', label='random spacing')
a.loglog(r, M['baseline']['generated']['C'], c=GEN, lw=0.9, label='model, generated'); a.loglog(r, M['baseline']['flow_network']['C'], c=FLOW, lw=0.9, label='model, flow network')
a.axvspan(0.3, 8, color='#f3f3f3', lw=0, zorder=0); a.set(xlabel='r along hole (m)', ylabel='correlation integral C(r)', xlim=(0.1, 20))
a.legend(fontsize=5.8, frameon=False, loc='lower right'); a.set_title('a. pooled over boreholes', loc='left', fontsize=8)
b = ax[1]; names = [k for k in bh if k != 'pooled']; names = sorted(names, key=lambda k: bh[k]['D1'])
for i, k in enumerate(names):
    x = bh[k]; b.plot([x['null_p10'], x['null_p90']], [i, i], c=NULLC, lw=3, alpha=0.35, solid_capstyle='butt')
    b.plot(x['D1'], i, 'o', ms=4, c=FIELD if x['p_clustered'] < 0.05 else 'white', mec=FIELD)
b.set_yticks(range(len(names))); b.set_yticklabels([f"{k} ({bh[k]['n']})" for k in names], fontsize=6.3)
b.axvline(1, c='#cccccc', lw=0.6, ls=':'); b.set(xlabel='D$_1$ (0.3–8 m)', xlim=(0.4, 1.5))
b.set_title('b. per borehole (filled: p < 0.05)', loc='left', fontsize=8)
b.legend(handles=[plt.Line2D([], [], c=NULLC, lw=3, alpha=0.35, label='random, 10–90%')], fontsize=5.8, frameon=False, loc='center right', bbox_to_anchor=(1.04, 0.47))
c = ax[2]
for i, v in enumerate(VARS):
    c.plot(M[v]['generated']['D1'] + 2, i, 'o', c=GEN, ms=4); c.plot(M[v]['flow_network']['D1'] + 2, i, 'o', c=FLOW, ms=4)
c.axvline(p['D1'] + 2, color=FIELD, lw=1.6); c.text(p['D1'] + 2 - 0.01, -0.85, f"ISC logs {p['D1'] + 2:.2f}", ha='right', fontsize=6.3, color=FIELD)
c.axvspan(p['null_p10'] + 2, p['null_p90'] + 2, color=NULLC, alpha=0.25, lw=0)
c.set_yticks(range(len(VARS))); c.set_yticklabels(VARS); c.invert_yaxis(); c.set_ylim(4.6, -1.2)
c.set(xlabel='3D-equivalent (D$_1$ + 2)', xlim=(2.78, 3.05)); c.set_title('c. model sections, same estimator', loc='left', fontsize=8)
c.legend(handles=[plt.Line2D([], [], ls='none', marker='o', c=GEN, ms=4, label='generated'), plt.Line2D([], [], ls='none', marker='o', c=FLOW, ms=4, label='flow network')],
         fontsize=5.8, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2)
fig.savefig(str(_ROOT / "figures_out") + '/borehole_corr_dim.png', dpi=250, bbox_inches='tight'); fig.savefig(str(_ROOT / "figures_out") + '/borehole_corr_dim.pdf', bbox_inches='tight')
