"""Figure for SENS1 (descriptive figure of frozen results).
a  per-pair Theis dlogT vs dlogS (23 usable pairs); INJ1.P1 pairs highlighted with the V2 shift (-0.15, -0.15) as arrows.
   Lines of constant dlogD = dlogT - dlogS run at 45 degrees, so the rate correction moves pairs along them.
b  mean dlogD, dlogT, dlogS with bootstrap 95 % CI for V0 (as reported), V1 (INJ1.P1 excluded), V2 (INJ1.P1 rate-corrected).
  python fig_sens1.py -> figures_out/sens1_fig_1.png/.pdf"""
import os, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT = 'figures_out/sens1_fig_1'
assert not os.path.exists(OUT + '.png') and not os.path.exists(OUT + '.pdf')
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'xtick.color': '#555555', 'ytick.color': '#555555'})
S = json.load(open('figures_out/sens1_summary.json'))
d = pd.read_csv('../../data/cri_paired_D_v12.csv'); d = d[d.usable.astype(bool)].reset_index(drop=True)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.6), gridspec_kw=dict(wspace=0.45))
a = ax[0]; m = d.source == 'inj1p1'
for k in np.arange(-1.5, 2.01, 0.5): a.plot([-2, 2], [-2 - k, 2 - k], color='0.92' if k else '0.75', lw=0.6, zorder=0)
a.text(0.95, 0.83, 'Δlog D = 0', rotation=45, fontsize=5.5, color='0.5')
a.plot(d.dlogT_theis[~m], d.dlogS_theis[~m], 'o', ms=3.4, mfc='none', mec='#2c6e9b', mew=0.8, label='Other sources (18 pairs)')
a.plot(d.dlogT_theis[m], d.dlogS_theis[m], 'o', ms=3.6, color='#c0392b', label='INJ1.P1 source (5 pairs)')
for _, r in d[m].iterrows():
    a.annotate('', (r.dlogT_theis - 0.15, r.dlogS_theis - 0.15), (r.dlogT_theis, r.dlogS_theis), arrowprops=dict(arrowstyle='->', color='#c0392b', lw=0.6))
a.plot([], [], color='#c0392b', lw=0.6, label='Rate correction (V2)')
lim = (-1.2, 1.2); a.set_xlim(lim); a.set_ylim(lim); a.set_box_aspect(1); a.axhline(0, color='0.3', lw=0.5); a.axvline(0, color='0.3', lw=0.5)
a.set_xlabel('Δ log$_{10}$ T (post − pre, Theis)'); a.set_ylabel('Δ log$_{10}$ S (post − pre, Theis)'); a.legend(frameon=False, fontsize=5.8, loc='lower left')
a.set_title('a  A flow-rate error shifts T and S equally\nand leaves diffusivity unchanged', loc='left', fontsize=7.5)
a = ax[1]; cols = {'V0': '#555555', 'V1': '#2c6e9b', 'V2': '#c0392b'}
labs = {'V0': 'V0 as reported (23)', 'V1': 'V1 without INJ1.P1 (18)', 'V2': 'V2 INJ1.P1 rate-corrected (23)'}
for i, (key, nm) in enumerate((('mean_dlogD', 'Δlog D'), ('mean_dlogT', 'Δlog T'), ('mean_dlogS', 'Δlog S'))):
    for j, v in enumerate(('V0', 'V1', 'V2')):
        y = i + (j - 1) * 0.22; mu = S[v][key]; lo, hi = S[v]['ci'][key]
        a.plot([lo, hi], [y, y], color=cols[v], lw=1.0); a.plot(mu, y, 'o', ms=3.6, color=cols[v], label=labs[v] if i == 0 else None)
a.axvline(0, color='0.3', lw=0.6); a.set_yticks([0, 1, 2]); a.set_yticklabels(['Δlog D', 'Δlog T', 'Δlog S']); a.invert_yaxis(); a.set_box_aspect(1)
a.set_xlabel('Mean change over pairs (log$_{10}$), 95 % bootstrap CI'); a.legend(frameon=False, fontsize=5.8, loc='lower right')
a.set_title('b  Diffusivity gain holds without INJ1.P1\n(+0.43 → +0.34; T/S split stays mixed)', loc='left', fontsize=7.5)
for a in ax:
    for s in a.spines.values(): s.set_linewidth(0.7); s.set_color('#8a8a8a')
fig.savefig(OUT + '.png', dpi=220, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print('wrote', OUT)
