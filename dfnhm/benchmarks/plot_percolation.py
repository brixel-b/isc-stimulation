"""Figure for the percolation benchmarks: spanning probability vs p (percolation_benchmark.json) and correlation length (corr_length.json)."""
import os, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 7.5, "axes.linewidth": 0.6, "axes.edgecolor": "#5a5a5a", "axes.spines.top": False, "axes.spines.right": False})
P = json.load(open(f'{H}/percolation_benchmark.json')); X = json.load(open(f'{H}/corr_length.json'))
COL = ['#08519c', '#6baed6', '#7a7a7a', '#d94801', '#fdae6b', '#54278f']; LS = ['-', '--', '-', '-', '--', '-']
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=0.35, width_ratios=[1.35, 1]))
a = ax[0]
SH = dict(zip(P, ['sticks 4 m, one direction', 'sticks 2 m, one direction', 'sticks 4 m, either direction', 'power law 1–40 m, either', 'power law 1–40 m, one direction', 'power law + background sets']))
for (k, v), c, ls in zip(P.items(), COL, LS):
    a.plot(v['p_target'], v['P'], ls, c=c, lw=1.3, label=f"{SH[k]}: p$_c$ = {v['pc_nl2']:.2f}")
a.axvline(5.637, c='k', lw=0.6, ls=(0, (3, 2))); a.text(5.58, 1.02, 'stick reference 5.637\n(Li & Zhang 2009)', ha='right', va='bottom', fontsize=6.3)
a.set(xlabel='percolation parameter N⟨l²⟩/L²', ylabel='spanning probability', ylim=(-0.03, 1.15), xlim=(2.5, 8.5))
a.legend(fontsize=5.8, frameon=False, loc='upper left', bbox_to_anchor=(-0.02, -0.2), ncol=2, columnspacing=1.0); a.set_title('a. connectivity threshold, L = 80 m (200 networks per point)', loc='left', fontsize=8)
b = ax[1]; r = np.array(sorted(float(k) for k in X if k.replace('.', '').isdigit()))
xi = np.array([X[f'{x}' if f'{x}' in X else f'{x:.2f}']['xi'] for x in r]); lo = np.array([X[str(x)]['xi10'] for x in r]); hi = np.array([X[str(x)]['xi90'] for x in r])
b.fill_between(1 - r, lo, hi, color='#c6dbef', lw=0); b.plot(1 - r, xi, 'o-', c='#08519c', ms=3.5, lw=1.2, label='ξ (median, 10–90%)')
b.plot(1 - r, [X[str(x)]['largest_extent'] for x in r], 's--', c='#7a7a7a', ms=3, lw=0.8, label='largest cluster extent')
x = np.geomspace(0.05, 0.7, 50); b.plot(x, xi[0] * (x / (1 - r[0])) ** (-4 / 3), c='k', lw=0.6, ls=':', label='ν = 4/3 (infinite system)')
b.axhline(80, c='#5a5a5a', lw=0.6); b.text(0.06, 82, 'domain size', fontsize=6.3, color='#5a5a5a')
b.set(xscale='log', yscale='log', xlabel='1 − p/p$_c$', ylabel='correlation length (m)', ylim=(3, 300))
b.legend(fontsize=5.8, frameon=False, loc='upper right')
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
b.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.5])); b.xaxis.set_minor_locator(NullLocator()); b.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
b.text(0.055, 3.6, 'ξ saturates at ~L/3: finite domain', fontsize=6.2, color='#5a5a5a'); b.set_title('b. correlation length below p$_c$ (power-law DFN)', loc='left', fontsize=8)
fig.savefig(f'{H}/percolation_benchmarks.png', dpi=250, bbox_inches='tight'); fig.savefig(f'{H}/percolation_benchmarks.pdf', bbox_inches='tight')
