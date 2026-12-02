"""Clauser-style scale plot: transmissivity vs measurement scale, before and after stimulation (field data only).
Intervals: pulse-test T, scale = packed interval length. Links: cross-hole Theis T, scale = source-observer distance r."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
INK, INK2, BLK, BLU, GRY = '#222222', '#6b6b6b', '#1a1a1a', '#257de0', '0.55'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.frameon': False})
A = pd.read_csv(str(_ROOT / "data") + '/aperture_all_intervals.csv', index_col=0)
IC = pd.read_csv(str(_ROOT / "data") + '/ISC_interval_coordinates.csv'); IC = IC[IC.kind == 'monitoring']; IC['key'] = IC.interval.str.replace('.', '', regex=False).str.lower()
Lint = (IC.set_index('key').bottom_m - IC.set_index('key').top_m)
A = A.join(Lint.rename('L'), how='inner'); A['T0'] = A.logk0 - A.dk; A['T1'] = A.logk1 - A.dk
P = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D.csv'); P['T0l'] = np.log10(P.T0); P['T1l'] = np.log10(P.T1)
x = np.r_[np.log10(A.L), np.log10(P.r)]; y0 = np.r_[A.T0, P.T0l]; y1 = np.r_[A.T1, P.T1l]; kind = np.r_[np.zeros(len(A)), np.ones(len(P))]
f0, f1 = stats.linregress(x, y0), stats.linregress(x, y1)
rng = np.random.default_rng(0); bs = []
for _ in range(4000):
    i = rng.integers(0, len(x), len(x)); bs.append(np.polyfit(x[i], y0[i], 1)[0] - np.polyfit(x[i], y1[i], 1)[0])
bs = np.array(bs); dsl = f0.slope - f1.slope
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), layout='constrained')
a = ax[0]; xx = np.linspace(x.min() - 0.05, x.max() + 0.05, 50)
for (yy, f, c, lab, mk) in ((y0, f0, GRY, 'before', 'o'), (y1, f1, BLU, 'after', 'o')):
    a.plot(10 ** x[kind == 0], yy[kind == 0], 's', mfc='white' if lab == 'before' else c, mec=c, mew=1.0, ms=4.5)
    a.plot(10 ** x[kind == 1], yy[kind == 1], 'o', mfc='white' if lab == 'before' else c, mec=c, mew=0.8, ms=3.2, alpha=0.9)
    a.plot(10 ** xx, f.intercept + f.slope * xx, color=c, lw=1.4, ls='--' if lab == 'before' else '-', label=f'{lab}: slope {f.slope:+.2f} per decade')
for k in A.index[A.stimulated]: a.annotate('', (A.L[k], A.T1[k]), (A.L[k], A.T0[k]), arrowprops=dict(arrowstyle='-|>', color=BLU, lw=0.6, mutation_scale=5, alpha=0.7))
a.set_xscale('log'); a.set_xticks([2, 3, 5, 10, 20, 30]); a.set_xticklabels(['2', '3', '5', '10', '20', '30']); a.minorticks_off(); a.set_ylim(-10.2, -4.2); a.set_xlabel('measurement scale (m)\ninterval length  |  source–observer distance'); a.set_ylabel('log T (m²/s)')
h = [plt.Line2D([], [], marker='s', ls='none', mfc='white', mec=INK2, ms=4.5), plt.Line2D([], [], marker='o', ls='none', mfc='white', mec=INK2, ms=3.2)]
l1 = a.legend(fontsize=5.8, loc='lower right'); a.add_artist(l1); a.legend(h, ['packed intervals (pulse tests)', 'cross-hole links (Theis)'], fontsize=5.8, loc='upper left', bbox_to_anchor=(0, 1.04))
a.set_title('a.', loc='left', fontsize=8, weight='bold')
a = ax[1]; edges = [0, np.log10(3), np.log10(6), np.log10(10), np.log10(30)]; mids, s0, s1, g = [], [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (x >= lo) & (x < hi)
    if m.sum() >= 4: mids.append(10 ** x[m].mean()); s0.append(y0[m].std(ddof=1)); s1.append(y1[m].std(ddof=1)); g.append((y1 - y0)[m].mean())
a.plot(mids, s0, 'o--', color=GRY, mfc='white', ms=4, lw=1.2, label='spread before'); a.plot(mids, s1, 'o-', color=BLU, ms=4, lw=1.2, label='spread after')
a.set_xscale('log'); a.set_xticks([3, 5, 10, 20]); a.set_xticklabels(['3', '5', '10', '20']); a.minorticks_off(); a.set_xlabel('measurement scale (m)'); a.set_ylabel('std of log T within scale bin')
a2 = a.twinx(); a2.plot(mids, g, 'D:', color=INK, ms=3.5, lw=1.0, label='mean gain Δlog T'); a2.set_ylabel('mean Δlog T', color=INK); a2.tick_params(colors=INK2)
a2.spines['top'].set_visible(False); [a2.spines[s].set_color(INK2) for s in ('right', 'left', 'bottom')]
hh = a.get_legend_handles_labels(); h2 = a2.get_legend_handles_labels(); a.legend(hh[0] + h2[0], hh[1] + h2[1], fontsize=5.8, loc='upper right')
a.set_title('b.', loc='left', fontsize=8, weight='bold')
for q in ax:
    for s_ in ('top', 'right'): q.spines[s_].set_visible(False) if q is not ax[1] or s_ == 'top' else None
fig.savefig(str(_ROOT / "figures_out") + '/scale_effect_pre_post.pdf'); fig.savefig(str(_ROOT / "figures_out") + '/scale_effect_pre_post.png', dpi=300)
print(f'slope before {f0.slope:+.2f} (r {f0.rvalue:.2f}, p {f0.pvalue:.3f}) | after {f1.slope:+.2f} (r {f1.rvalue:.2f}, p {f1.pvalue:.3f}) | flattening {dsl:+.2f}, bootstrap 90% CI [{np.percentile(bs,5):+.2f}, {np.percentile(bs,95):+.2f}], P(>0) {np.mean(bs>0):.2f}')
print('bins (scale m, std before, std after, mean gain):', [(round(m, 1), round(a_, 2), round(b_, 2), round(c_, 2)) for m, a_, b_, c_ in zip(mids, s0, s1, g)])
print('links only: slope before %+.2f after %+.2f | intervals only: before %+.2f after %+.2f' % (np.polyfit(np.log10(P.r), P.T0l, 1)[0], np.polyfit(np.log10(P.r), P.T1l, 1)[0], np.polyfit(np.log10(A.L), A.T0, 1)[0], np.polyfit(np.log10(A.L), A.T1, 1)[0]))
