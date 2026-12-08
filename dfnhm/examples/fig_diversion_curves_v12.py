"""Pre- and post-stimulation constant-rate responses (field vs v12 realisation, display only) for the two illustrated pairs.
Pressure normalised by the injection rate of each test (INJ1.P1: 50 -> 200 mL/min). Left: log-log with Bourdet derivatives (L = 0.2); right: linear.
  python fig_diversion_curves_v12.py SEED SRC1 OBS1 SRC2 OBS2"""
import os, sys, pickle, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dfnhm import derivfit as DF
sd, P1, P2 = int(sys.argv[1]), (sys.argv[2], sys.argv[3]), (sys.argv[4], sys.argv[5])
X = pickle.load(open(f'out/concept_campaign/site_v12_test_parts/patch_{sd}.pkl', 'rb')); CV = X['curves']
diag = pickle.load(open('../../data/rawcri_v12/v12_diag.pkl', 'rb')); F = pd.read_csv('../../data/cri_paired_D_v12.csv')
NM = lambda k: k[:4].upper() + '.' + k[4:].upper()
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.4)); fig.subplots_adjust(hspace=0.45, wspace=0.28)
COL = {'pre': '#1f77b4', 'post': '#d62728'}
for r, (s, o) in enumerate((P1, P2)):
    row = F[(F.source == s) & (F.obs == o)].iloc[0]; q = {'pre': row.Qpre, 'post': row.Qpost}
    for camp, key in (('pre', 'pre'), ('post', 'HS1')):
        c = COL[camp]; g = diag.get((f'{s}-{o}', camp))
        if g is not None:
            ax[r, 0].plot(g['tb'], np.asarray(g['pb']) / q[camp], 'o', ms=2, color=c, alpha=0.8)
            if len(g['td']): ax[r, 0].plot(g['td'], np.asarray(g['d']) / q[camp], 'o', ms=2.2, mfc='none', mec=c, mew=0.5)
            ax[r, 1].plot(np.asarray(g['tb']) / 3600, np.asarray(g['pb']) / q[camp], 'o', ms=1.6, color=c, alpha=0.8, label=f'field {camp}')
        t, d = CV[key][s]; t = np.asarray(t); p = np.asarray(d[o]) / 1e3 / q[camp]; mk = (t > 0) & (p > 1e-6)
        ax[r, 0].plot(t[mk], p[mk], color=c, lw=1.2); tb, pb = DF.logbin(t[mk], p[mk], 1.0, t[mk][-1], model_grid=True); td, dd = DF.bourdet(tb, pb); kk = dd > 1e-6
        ax[r, 0].plot(td[kk], dd[kk], color=c, lw=0.9, ls='--'); ax[r, 1].plot(t[mk] / 3600, p[mk], color=c, lw=1.2, label=f'model {camp}')
        te = row.te_post if camp == 'post' else row.te_pre; ax[r, 0].axvline(te, color=c, lw=0.5, ls=':'); ax[r, 1].axvline(te / 3600, color=c, lw=0.5, ls=':')
    a = ax[r, 0]; a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(1, None); a.set_ylim(1e-4, None); a.set_xlabel('time (s)', fontsize=6.5); a.set_ylabel('$\\Delta$p / Q  (kPa per mL/min)', fontsize=6.5)
    a.tick_params(labelsize=5.5); b = ax[r, 1]; b.set_xlim(0, None); b.set_ylim(0, None); b.set_xlabel('time (h)', fontsize=6.5); b.tick_params(labelsize=5.5)
    lab = 'winner' if r == 0 else 'left behind'
    a.set_title(f'{"ab"[r]}  {NM(s)} $\\rightarrow$ {NM(o)} ({lab}): field $\\Delta$log D = {row.dlogD_theis:+.2f}, $\\Delta$log S = {row.dlogS_theis:+.2f}', fontsize=7, loc='left')
ax[0, 1].legend(fontsize=5.5, loc='lower right')
ax[0, 0].plot([], [], 'k-', lw=1, label='model $\\Delta$p'); ax[0, 0].plot([], [], 'k--', lw=0.9, label='model derivative'); ax[0, 0].plot([], [], 'ko', ms=2, label='field $\\Delta$p')
ax[0, 0].plot([], [], 'o', ms=2.2, mfc='none', mec='k', label='field derivative'); ax[0, 0].legend(fontsize=5, loc='upper left')
fig.text(0.5, 0.005, f'blue = pre-stimulation, red = post-stimulation; v12 realisation {sd} (post = after all six stimulations); dotted vertical = end of the field fit window. '
         'Pressures normalised by each test rate. Display only.', fontsize=5.3, ha='center')
stem = f'figures_out/diversion_curves_v12_r{sd}'; k = 1
while os.path.exists(stem + '.png'): stem = f'figures_out/diversion_curves_v12_r{sd}_{k}'; k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
print(stem)
