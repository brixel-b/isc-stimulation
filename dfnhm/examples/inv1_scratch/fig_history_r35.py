import json, numpy as np, sys, os
sys.path.insert(0, '.'); import inv1_core as I
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = json.load(open('inv1_scratch/history_r35.json')); f = [h for h in H if h['kind'] == 'f']; it = np.arange(1, len(f) + 1)
c = np.array([h['cost'] for h in f]); d = np.array([h['data'] for h in f]); p = np.array([h['prior'] for h in f]); X = np.array([h['x'] for h in f])
best = np.minimum.accumulate(c); acc = c <= best + 1e-9
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9)); a = ax[0]
a.plot(it, best, color='k', lw=1.2, label='objective (best so far)'); a.plot(it[acc], c[acc], 'o', color='k', ms=3); a.plot(it[~acc], c[~acc], 'x', color='#d62728', ms=4, label='rejected trial step')
a.plot(it, d, color='#1f77b4', lw=0.8, ls='--', label='data part'); a.plot(it, p, color='#ff7f0e', lw=0.8, ls=':', label='prior part')
a.axhline(len([1 for _ in range(60)]), color='0.6', lw=0.6, ls='-.'); a.text(it[-1], 62, 'noise level (60 rows)', fontsize=5, ha='right', va='bottom', color='0.4')
a.set_yscale('log'); a.set_xlabel('objective evaluation (each followed by a 19-run Jacobian)', fontsize=6); a.set_ylabel('sum of squared whitened residuals', fontsize=6)
a.set_title('a  stage 1, realisation 35, start at v11', fontsize=7, loc='left'); a.tick_params(labelsize=6); a.legend(fontsize=5)
b = ax[1]; sel = ['logT_S3.1', 'logT_S3.2', 'logT_dmg_S3', 'logT_interval', 'logS_S1.1', 'logS_S1.2', 'logT_S1.0']
cols = plt.cm.tab10(np.arange(len(sel)))
for k, n in enumerate(sel):
    j = I.NAMES1.index(n); b.plot(it[acc], X[acc, j], '-o', ms=2, lw=0.9, color=cols[k], label=n.replace('log', '').replace('_', ' '))
b.axhline(0, color='0.85', lw=0.6, zorder=0); b.axhline(3, color='0.6', lw=0.6, ls=':'); b.text(it[-1], 2.9, 'bound (+3)', fontsize=5, va='top', ha='right', color='0.4'); b.xaxis.get_major_locator().set_params(integer=True)
b.set_xlabel('objective evaluation (accepted steps)', fontsize=6); b.set_ylabel('log10 multiplier vs v11', fontsize=6); b.tick_params(labelsize=6)
b.set_title('b  parameter paths', fontsize=7, loc='left'); b.legend(fontsize=5, ncol=2, loc='center right')
fig.tight_layout(); os.makedirs('figures_out', exist_ok=True)
for e in ('png', 'pdf'): fig.savefig(f'figures_out/inv1_objective_history_r35.{e}', dpi=250)
print(c[0], c[-1], d[-1], p[-1])
