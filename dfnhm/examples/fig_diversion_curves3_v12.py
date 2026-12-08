"""Pre and post on the same panel for the two illustrated pairs (field dots, model lines; blue = pre, red = post; vertical = end of field fit window).
Pressure per unit rate. Display only.  python fig_diversion_curves3_v12.py SEED SRC1 OBS1 SRC2 OBS2 [lin]"""
import os, sys, pickle, numpy as np, pandas as pd
sd, P1, P2 = int(sys.argv[1]), (sys.argv[2], sys.argv[3]), (sys.argv[4], sys.argv[5]); LIN = 'lin' in sys.argv[6:] or 'semilog' in sys.argv[6:]; SEMI = 'semilog' in sys.argv[6:]   # semilog: linear time (h), log10 of dp/Q
X = pickle.load(open(f'out/concept_campaign/site_v12_test_parts/patch_{sd}.pkl', 'rb')); CV = X['curves']
diag = pickle.load(open('../../data/rawcri_v12/v12_diag.pkl', 'rb')); F = pd.read_csv('../../data/cri_paired_D_v12.csv')
NM = lambda k: k[:4].upper() + '.' + k[4:].upper(); COL = {'pre': '#1f77b4', 'post': '#d62728'}
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
LIGHT = 'light' in sys.argv[6:]   # light: thinner (0.7) and lighter grey spines and ticks
if LIGHT: plt.rcParams.update({'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'xtick.color': '#8a8a8a', 'ytick.color': '#8a8a8a', 'xtick.labelcolor': 'k', 'ytick.labelcolor': 'k', 'xtick.major.width': 0.7, 'ytick.major.width': 0.7, 'xtick.minor.width': 0.5, 'ytick.minor.width': 0.5})
NARROW = 'narrow' in sys.argv[6:]; TALL = 'tall' in sys.argv[6:]   # tall: from the narrow version, width x0.8 and height x1.2 (panels no longer square)
fw, fh = (6.4 * 0.8 * 0.8, 3.6 * 0.8 * 1.2) if TALL else (6.4 * (0.8 if NARROW else 1.0), 3.6 * (0.8 if NARROW else 1.0))
SHY = 'sharey' in sys.argv[6:]   # sharey: common y axis (labels on the left panel only)
fig, ax = plt.subplots(1, 2, figsize=(fw, fh), sharey=SHY); u = 3600.0 if LIN else 1.0
for r, (s, o) in enumerate((P1, P2)):
    a = ax[r]; row = F[(F.source == s) & (F.obs == o)].iloc[0]
    for camp, key in (('pre', 'pre'), ('post', 'HS1')):
        q = row.Qpre if camp == 'pre' else row.Qpost; te = row.te_pre if camp == 'pre' else row.te_post; c = COL[camp]; g = diag.get((f'{s}-{o}', camp))
        if g is not None: a.plot(np.asarray(g['tb']) / u, np.asarray(g['pb']) / q, 'o', ms=1.6 if LIN else 2, color=c, label=f'field {camp} ({q:g} mL/min)')
        t, d = CV[key][s]; t = np.asarray(t); p = np.asarray(d[o]) / 1e3 / q; mk = (t > 0) & (p > 1e-7); a.plot(t[mk] / u, p[mk], color=c, lw=1.2, label=f'model {camp} (v12 r{sd})')
        a.axvline(te / u, color=c, lw=0.6, ls=':')
    xm = row.te_pre / u   # x limit = end of the pre-stimulation (blue) field fit window
    if SHY and not LIN: a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(1, xm); a.set_ylim(1e-4, 2.0)
    elif SEMI: a.set_xlim(0, xm); a.set_yscale('log'); a.set_ylim(1e-4, None)
    elif LIN: a.set_xlim(0, xm); a.set_ylim(0, None)
    else: a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(1, xm); a.set_ylim(1e-4, None)
    if not TALL: a.set_box_aspect(1)
    lab = 'winner' if r == 0 else 'left behind'
    a.set_title(f'{"ab"[r]}  {NM(s)} $\\rightarrow$ {NM(o)} ({lab})\nfield $\\Delta$log D = {row.dlogD_theis:+.2f}, $\\Delta$log S = {row.dlogS_theis:+.2f}', fontsize=7, loc='left')
    a.set_xlabel('time (h)' if LIN else 'time (s)', fontsize=6.5); a.tick_params(labelsize=5.5); a.legend(fontsize=5, loc='lower right' if (LIN and not SEMI) else 'upper left' if not SEMI else 'lower right')
ax[0].set_ylabel('$\\Delta$p / Q (kPa per mL/min)', fontsize=6.5)
fig.text(0.5, -0.03, f'blue = pre-stimulation, red = post (after all six stimulations);\ndots = field, lines = model (v12 realisation {sd}); dotted = end of field fit window. Display only.', fontsize=5.5, ha='center')
fig.tight_layout()
base = f'figures_out/diversion_curves3_v12_r{sd}' + ('_semilog' if SEMI else '_lin' if LIN else '') + ('_tall' if TALL else '_sq' + ('_narrow' if NARROW else '')) + ('_light' if LIGHT else '') + ('_sharey' if SHY else ''); stem = base; k = 1
while os.path.exists(stem + '.png'): stem = f'{base}_{k}'; k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
print(stem)
