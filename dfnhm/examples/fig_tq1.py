"""TQ1 figure: tunnel capture fraction at 200 min, field vs INV1 (pre, post) and no change, per source. Descriptive plot of tq1_summary.json.
  python fig_tq1.py -> figures_out/tq1_capture[_k].png/.pdf"""
import os, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, 'figures_out')
S = json.load(open(sorted(glob.glob(os.path.join(FIG, 'tq1_summary*.json')))[0])); M = S['per_realisation']; used = list(M.keys())
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7})
SRC = [('inj1p1', 'INJ1.P1'), ('inj1p4', 'INJ1.P4'), ('inj2p4', 'INJ2.P4')]
fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.6), sharey=True, gridspec_kw=dict(wspace=0.08))
for a, (s, lab) in zip(ax, SRC):
    f = S['field']['capture'][s]; a.plot([0, 1], [f['pre'], f['post']], 'o-', color='k', lw=1.2, ms=5, label='field (AU tunnel)', zorder=3)
    for st, x, c in (('pre', 0, '#d62728'), ('post', 1, '#d62728')):
        v = np.array([M[r][f'{s}|{st}'] for r in used]); a.vlines(x + 0.06, *np.percentile(v, [10, 90]), color=c, lw=1.2, alpha=0.5)
    v0 = np.median([M[r][f'{s}|pre'] for r in used]); v1 = np.median([M[r][f'{s}|post'] for r in used])
    a.plot([0.06, 1.06], [v0, v1], 's--', color='#d62728', lw=1, ms=4.5, label='INV1 (median, 10-90 %)')
    a.plot([0.06, 1.06], [v0, v0], ':', color='0.5', lw=1, label='no change')
    d = S['per_source'][s]; a.set_title(f'{lab}   $\\Delta$ field {d["field_delta"]:+.2f}, INV1 {d["inv1_delta"]:+.2f}', fontsize=6.5, loc='left')
    a.set_xticks([0, 1]); a.set_xticklabels(['pre', 'post'], fontsize=6.5); a.set_xlim(-0.3, 1.35); a.set_yscale('log'); a.tick_params(labelsize=6); a.set_box_aspect(1.1)
ax[0].set_ylabel(f'tunnel capture at {S["t_c_min"]:.0f} min\n($\\Delta Q_{{tunnel}}$ / $Q_{{inj}}$)', fontsize=6.5); ax[0].legend(fontsize=5.2, loc='lower right')
fig.text(0.5, -0.04, f'T1 direction: {S["T1"]["verdict"]} ({S["T1"]["agree"]}/3); T2 skill: {S["T2"]["verdict"]} (error {S["T2"]["E_inv1"]:.2f} vs {S["T2"]["E_nochange"]:.2f}); '
         f'largest increase: field {S["T3"]["field_largest"].upper()}, INV1 {S["T3"]["inv1_largest"].upper()}. $\\Delta$ = log10(c$_{{post}}$/c$_{{pre}}$).', fontsize=5.4, ha='center')
st = os.path.join(FIG, 'tq1_capture'); k = 1
while os.path.exists(st + '.png'): st = os.path.join(FIG, f'tq1_capture_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{st}.{e}', dpi=250, bbox_inches='tight')
print('written', st)
