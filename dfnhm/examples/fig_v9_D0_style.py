"""v9 log(D/D0) vs log D0 in the style of the field figure (figS_cri_diffusivity_theis, panel b): 0.5-log bins (mean +- s.e., n under
each bin), OLS fit on all values with a bootstrap 95 % band, exponent label, +-2 sigma repeat-noise band (SD 0.08), light grid.
(a) field, Theis v1.3, usable interval pairs; (b) synthetic, targeted zones; (c) synthetic, control: other fault zone.
Held-out realisations 27-50, after HS1. Synthetic bootstrap and bin s.e. resample realisations (values within one realisation
are not independent); field bootstrap resamples interval pairs."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, glob, re, pickle, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
import analyse_v7 as V
INK, INK2, GREY, BLUE, ORANGE = '#222222', '#6b6b6b', '#9a9a9a', '#257de0', '#f47230'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
LOGAX = os.environ.get('LOGAX') == '1'; SD = 0.08; EDGES = np.arange(-2.5, 0.01, 0.5); XX = np.linspace(-2.75, 0.2, 30); NB = 4000
K, U, F = V.K, V.U, V.F
fD0, fr = np.log10(F.D0.values), np.log10(F.D1.values / F.D0.values); okf = U & np.isfinite(fr) & np.isfinite(fD0)
def load(tag, mode): return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'out/concept_campaign/site{tag}_parts/{mode}_[0-9]*.pkl')}
def pairs(R):
    X0 = np.full((len(R), len(K)), np.nan); X1 = X0.copy()
    for a, s in enumerate(sorted(R)):
        L0, L1 = R[s]['links0'], R[s]['snaps']['HS1']['links']
        for j, k in enumerate(K):
            if L0[k][0] and L1[k][0] and L0[k][1] > 0 and L1[k][1] > 0: X0[a, j], X1[a, j] = np.log10(L0[k][1]), np.log10(L1[k][1] / L0[k][1])
    X0[:, ~U] = np.nan; X1[:, ~U] = np.nan
    return X0, X1

def panel(a, x, y, grp, c, title, pt_label):
    """x, y values; grp = resampling unit for bootstrap / s.e. (realisation index, or pair index for the field)."""
    a.axhspan(-2 * SD, 2 * SD, color=GREY, alpha=.25, lw=0); a.axhline(0, c='0.3', lw=.8)
    a.scatter(x, y, s=12 if len(x) < 60 else 7, c=GREY, edgecolor='white', lw=.4, alpha=.55, zorder=3, label=pt_label)
    ug = np.unique(grp); rng = np.random.default_rng(7); idx = [np.flatnonzero(grp == g) for g in ug]
    boots = [np.concatenate([idx[i] for i in rng.integers(0, len(ug), len(ug))]) for _ in range(NB)]
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        k = (x >= lo) & ((x < hi) if hi < -0.01 else np.ones_like(x, bool))
        if k.sum() < 2: continue
        bm = [y[b][k[b]].mean() for b in boots[:1000] if k[b].any()]
        bx, by, be = x[k].mean(), y[k].mean(), float(np.std(bm, ddof=1))
        a.errorbar(bx, by, yerr=be, fmt='s', ms=6, c='k', mfc='k', mec='white', mew=.8, elinewidth=1.1, capsize=2.5, zorder=5)
        a.text(bx, by - be - 0.05, f'{int(k.sum())}', ha='center', va='top', fontsize=6, color='0.25', zorder=6)
    lr = stats.linregress(x, y); fits = np.array([np.polyfit(x[b], y[b], 1) for b in boots])
    lo_, hi_ = np.percentile(fits[:, 0][:, None] * XX + fits[:, 1][:, None], [2.5, 97.5], axis=0); slo, shi = np.percentile(fits[:, 0], [2.5, 97.5])
    a.fill_between(XX, lo_, hi_, color=c, alpha=.15, lw=0, zorder=2, label='fit, 95% CI')
    a.plot(XX, lr.intercept + lr.slope * XX, c=c, lw=1.2, zorder=4)
    a.text(-0.75, 1.42, f'$D/D_0 \\propto D_0^{{{lr.slope:.2f}}}$', color=c, fontsize=8, ha='center')
    a.text(-0.75, 1.30, f'[{slo:.2f}, {shi:.2f}]', color=c, fontsize=6, ha='center')
    a.set(xlim=(-2.75, 0.2), ylim=(-0.55, 1.75), xlabel=r'pre-stimulation log $D_0$ (m$^2$/s)')
    if LOGAX:   # same data and fits, drawn on log-log axes: tick labels as powers of ten
        from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
        a.xaxis.set_major_locator(FixedLocator([-2, -1, 0])); a.yaxis.set_major_locator(FixedLocator(np.log10([0.3, 1, 3, 10, 30])))
        a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'$10^{{{v:g}}}$')); a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{10 ** v:g}'))
        mn = np.log10(np.r_[np.arange(2, 10) * 1e-3, np.arange(2, 10) * 1e-2, np.arange(2, 10) * 1e-1, np.arange(2, 10), np.arange(2, 10) * 10])
        a.xaxis.set_minor_locator(FixedLocator(mn[(mn > -2.75) & (mn < 0.2)])); a.yaxis.set_minor_locator(FixedLocator(mn[(mn > -0.55) & (mn < 1.75)]))
        a.set_xlabel(r'pre-stimulation $D_0$ (m$^2$/s)')
    a.set_title(title, fontsize=7.5, color=INK, loc='left', pad=3)
    a.errorbar([], [], yerr=[], fmt='s', c='k', ms=5, label='bin mean ± s.e.')
    a.legend(fontsize=5.6, loc='lower left', frameon=True, framealpha=1, edgecolor='0.8')
    return lr.slope, (slo, shi), stats.spearmanr(x, y)[0], len(x)

fig, ax = plt.subplots(1, 3, figsize=(7.48, 3.2), constrained_layout=True, sharey=True)
out = {'field': panel(ax[0], fD0[okf], fr[okf], np.arange(okf.sum()), INK, 'field (Theis v1.3)', 'interval pair')}
for a, (key, tag, mode, nm, c) in zip(ax[1:], (('targeted', os.environ.get('V9TAG', '_v9_test'), 'patch', 'v9, targeted zones', BLUE),
                                              ('control', os.environ.get('V9C1TAG', '_v9_testC1'), 'patch_mis', 'v9, control: other fault zone', ORANGE))):
    X0, X1 = pairs(load(tag, mode)); m = np.isfinite(X0) & np.isfinite(X1); g = np.repeat(np.arange(X0.shape[0])[:, None], X0.shape[1], 1)
    out[key] = panel(a, X0[m], X1[m], g[m], c, nm, 'realisation × interval pair')
ax[0].set_ylabel(r'$D/D_0$, after HS1' if LOGAX else r'log($D/D_0$), after HS1')
for a_, l_ in zip(ax, 'abc'):
    for s in ('top', 'right'): a_.spines[s].set_visible(False)
    a_.grid(True, lw=0.4, color='#e6e6e6'); a_.set_axisbelow(True); a_.set_box_aspect(1.12)
    a_.annotate(l_ + '.', xy=(0, 1), xycoords='axes fraction', xytext=(-30, 4), textcoords='offset points', fontweight='bold', fontsize=9, ha='left', va='bottom')
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/v9_dD_vs_D0_style{"_loglog" if LOGAX else ""}.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
for k, (s, ci, r, n) in out.items(): print(f'{k}: slope {s:+.2f} [{ci[0]:+.2f}, {ci[1]:+.2f}], Spearman {r:+.2f}, n {n}')
