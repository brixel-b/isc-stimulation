"""Pre/post constant-rate responses for the two illustrated pairs, in the style of the INV1 curve grids (field black dots, model red line,
shaded = field fit window, vertical line = window end). Pressure divided by each test rate so pre and post are comparable. Display only.
  python fig_diversion_curves2_v12.py SEED SRC1 OBS1 SRC2 OBS2 [lin]"""
import os, sys, pickle, numpy as np, pandas as pd
sd, P1, P2 = int(sys.argv[1]), (sys.argv[2], sys.argv[3]), (sys.argv[4], sys.argv[5]); LIN = 'lin' in sys.argv[6:]
X = pickle.load(open(f'out/concept_campaign/site_v12_test_parts/patch_{sd}.pkl', 'rb')); CV = X['curves']
diag = pickle.load(open('../../data/rawcri_v12/v12_diag.pkl', 'rb')); F = pd.read_csv('../../data/cri_paired_D_v12.csv')
NM = lambda k: k[:4].upper() + '.' + k[4:].upper()
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 2, figsize=(5.6, 5.2)); u = 3600.0 if LIN else 1.0; LABS = []
for r, (s, o) in enumerate((P1, P2)):
    row = F[(F.source == s) & (F.obs == o)].iloc[0]; ymax = 0
    for c, (camp, key) in enumerate((('pre', 'pre'), ('post', 'HS1'))):
        a = ax[r, c]; q = row.Qpre if camp == 'pre' else row.Qpost; ts, te = (row.ts_pre, row.te_pre) if camp == 'pre' else (row.ts_post, row.te_post)
        g = diag.get((f'{s}-{o}', camp))
        if g is not None: a.plot(np.asarray(g['tb']) / u, np.asarray(g['pb']) / q, 'o', ms=1.4 if LIN else 1.8, color='k', label='field'); ymax = max(ymax, np.nanmax(np.asarray(g['pb']) / q))
        t, d = CV[key][s]; t = np.asarray(t); p = np.asarray(d[o]) / 1e3 / q; mk = (t > 0) & (p > 1e-7); a.plot(t[mk] / u, p[mk], color='#d62728', lw=1.1, label=f'v12 r{sd}'); ymax = max(ymax, p[mk].max())
        a.axvspan(ts / u, te / u, color='#1f77b4', alpha=0.08, lw=0); a.axvline(te / u, color='#1f77b4', lw=0.6)
        if LIN: a.set_xlim(0, None)
        else: a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(1, None)
        a.set_title(f'{NM(s)} $\\rightarrow$ {NM(o)}, {camp} ({q:g} mL/min)', fontsize=6.5); a.tick_params(labelsize=5.5)
        if c == 0: a.set_ylabel('$\\Delta$p / Q (kPa per mL/min)', fontsize=6)
        if r == 1: a.set_xlabel('time (h)' if LIN else 'time (s)', fontsize=6)
    for c in (0, 1): ax[r, c].set_ylim((0, 1.05 * ymax) if LIN else (1e-4, 2 * ymax))
    lab = 'winner' if r == 0 else 'left behind'
    LABS.append(f'{"ab"[r]}  {lab}: field $\\Delta$log D = {row.dlogD_theis:+.2f}, $\\Delta$log S = {row.dlogS_theis:+.2f}')
ax[0, 0].legend(fontsize=5.5, loc='upper left')
fig.suptitle(f'Pre vs post constant-rate tests: field vs model (v12 realisation {sd}; post = after all six stimulations)\nshaded = field fit window; pressure per unit rate; display only', fontsize=6.5, y=0.995)
fig.subplots_adjust(left=0.11, right=0.98, top=0.83, bottom=0.08, hspace=0.62, wspace=0.22)
for r in (0, 1): fig.text(0.5, ax[r, 0].get_position().y1 + 0.045, LABS[r], fontsize=7, ha='center', fontweight='bold')
stem = f'figures_out/diversion_curves2_v12_r{sd}' + ('_lin' if LIN else ''); k = 1; base = stem
while os.path.exists(stem + '.png'): stem = f'{base}_{k}'; k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250)
print(stem)
