"""M14 check v2: field trend (Brixel 2020 JGR SE, digitised; along-borehole distance) vs model rule M14 (perpendicular distance).
Along-hole -> perpendicular conversion: x_perp = f x_along, f = |cos(borehole axis, fault normal)|, from interval geometry and assumed
fault orientations S1 142/77, S3 183/65 (dip direction/dip): f = 0.62-0.96 by borehole and fault, median 0.86. Descriptive, not pre-registered."""
import os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
OUT = 'figures_out/m14_check_2'
assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf')), 'output exists'
d = np.loadtxt('data_digitised/brixel2020_logT_offfault_digitised_v1.csv', delimiter=','); x, y = np.clip(d[:, 0], 0, None), d[:, 1]
F, FLO, FHI = 0.86, 0.62, 0.96
P = stats.linregress(np.log10(np.maximum(x, 0.05)), y)
def field(xp, f): return P.intercept + P.slope * np.log10(np.maximum(xp / f, 0.05))   # field power law evaluated at perpendicular distance
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.6), gridspec_kw=dict(wspace=0.35))
for j, a in enumerate(ax):
    xs = np.linspace(0.05, 6, 300) if j == 0 else np.logspace(np.log10(0.05), np.log10(6), 300)
    xp = np.maximum(x * F, 0.05) if j else x * F
    a.scatter(xp, y, s=11, color='#9aa3ad', edgecolors='none', label=f'field pulse tests, distance × {F} (n = {len(x)})')
    a.fill_between(xs, -9.4 - 2.4 * np.log10(xs) - 1.9, -9.4 - 2.4 * np.log10(xs) + 1.9, color='#c0392b', alpha=0.10, lw=0, label='model scatter (± 1.9)')
    a.plot(xs, -9.4 - 2.4 * np.log10(xs), color='#c0392b', lw=1.5, label='model trend M14: −9.4 − 2.4 log x')
    a.fill_between(xs, field(xs, FLO), field(xs, FHI), color='#257de0', alpha=0.25, lw=0, label=f'field trend, conversion range f = {FLO}–{FHI}')
    a.plot(xs, field(xs, F), color='#257de0', lw=1.5, label=f'field trend: {P.intercept:.1f} {P.slope:+.1f} log(x/f) (± {P.stderr:.1f})')
    a.set_ylim(-14, -4); a.set_ylabel('log$_{10}$ T (m$^2$/s)'); a.set_box_aspect(1)
    if j: a.set_xscale('log'); a.set_xlabel('Perpendicular distance to fault core x (m)'); a.set_title('b  log x', loc='left')
    else: a.set_xlim(-0.3, 6.2); a.set_xlabel('Perpendicular distance to fault core x (m)'); a.set_title('a  linear axes', loc='left')
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=2, bbox_to_anchor=(0.5, -0.1), fontsize=6.5)
fig.savefig(OUT + '.png', dpi=250, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight')
xx = np.array([0.1, 0.5, 1, 2, 3, 5]); print('x', xx); print('field', field(xx, F).round(2)); print('M14  ', (-9.4 - 2.4 * np.log10(xx)).round(2))
