"""Check of the M14 off-fault T rule (log T = -9.4 - 2.4 log x) against log T vs off-fault distance from Brixel et al. (2020, JGR SE),
digitised from the published figure (Hough circle detection; ~87 of ~100 points; overlapping points near x = 0.2-0.5 m partly missed).
Descriptive check, not pre-registered. Panels: a linear axes (as published); b log x (the axis on which M14 is defined, x >= 0.05 m)."""
import os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
OUT = 'figures_out/m14_check_1'
assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf')), 'output exists'
d = np.loadtxt('data_digitised/brixel2020_logT_offfault_digitised_v1.csv', delimiter=','); x, y = np.clip(d[:, 0], 0, None), d[:, 1]
xc = np.maximum(x, 0.05)
L = stats.linregress(x, y); P = stats.linregress(np.log10(xc), y)
edges = np.array([0, .25, .75, 1.5, 2.5, 3.5, 6]); b = np.digitize(x, edges) - 1
bx = np.array([np.median(x[b == i]) for i in range(len(edges) - 1)]); bq = np.array([np.percentile(y[b == i], [25, 50, 75]) for i in range(len(edges) - 1)])
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.6), gridspec_kw=dict(wspace=0.35))
for j, a in enumerate(ax):
    xs = np.linspace(0.05, 6, 300) if j == 0 else np.logspace(np.log10(0.05), np.log10(6), 300)
    a.scatter(xc if j else x, y, s=12, color='#9aa3ad', edgecolors='none', label=f'field pulse tests (digitised, n = {len(x)})')
    a.errorbar(np.maximum(bx, .05) if j else bx, bq[:, 1], yerr=[bq[:, 1] - bq[:, 0], bq[:, 2] - bq[:, 1]], fmt='s', ms=4, color='k', lw=0.8, capsize=2, label='bin median (25–75 %)')
    a.plot(xs, -9.4 - 2.4 * np.log10(xs), color='#c0392b', lw=1.4, label='model rule M14: −9.4 − 2.4 log x')
    a.plot(xs, P.intercept + P.slope * np.log10(xs), color='#257de0', lw=1.0, ls='--', label=f'refit power law: {P.intercept:.1f} {P.slope:+.1f} log x (±{P.stderr:.1f})')
    a.plot(xs, L.intercept + L.slope * xs, color='#2f9e5b', lw=1.0, ls='-.', label=f'refit linear: {L.intercept:.1f} {L.slope:+.2f} x (±{L.stderr:.2f})')
    a.set_ylim(-14, -4); a.set_ylabel('log$_{10}$ T (m$^2$/s)'); a.set_box_aspect(1)
    if j: a.set_xscale('log'); a.set_xlabel('Off-fault distance x (m; x = 0 plotted at 0.05)'); a.set_title('b  log x (axis on which M14 is defined)', loc='left')
    else: a.set_xlim(-0.3, 6.2); a.set_xlabel('Off-fault distance x (m)'); a.set_title('a  linear axes (as published)', loc='left')
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=3, bbox_to_anchor=(0.5, -0.06), fontsize=6.5)
fig.savefig(OUT + '.png', dpi=250, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight')
