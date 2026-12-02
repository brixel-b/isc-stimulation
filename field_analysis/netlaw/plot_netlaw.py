import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import json, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar
from scipy import stats
BLK, BLU, GRY = '#1a1a1a', '#257de0', '0.55'; INK, INK2 = '#222222', '#6b6b6b'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.frameon': False})
P = pd.read_csv('netlaw_links.csv'); d0, d1, N = np.log10(P.D0.values), np.log10(P.D1.values), P.N.values; n = len(d0)
law = lambda x, a: 3 * np.log10(10 ** (x / 3) + a)
fit = lambda x, y: 10 ** minimize_scalar(lambda la: np.sum((y - law(x, 10 ** la)) ** 2), bounds=(-4, 1), method='bounded').x
a = fit(d0, d1); rng = np.random.default_rng(0); AB = []
for _ in range(2000): i = rng.integers(0, n, n); AB.append(fit(d0[i], d1[i]))
AB = np.array(AB); Ds, (Dlo, Dhi) = a ** 3, np.percentile(AB ** 3, [2.5, 97.5]); rms = np.sqrt(np.mean((d1 - law(d0, a)) ** 2))
xg = np.linspace(-2.7, 0.6, 200); CC = np.array([law(xg, b) for b in AB]); clo, chi = np.percentile(CC, [2.5, 97.5], 0)
lr = stats.linregress(d0, d1 - d0)
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), layout='constrained')
a1 = ax[0]
a1.plot(xg, xg, color='0.8', lw=0.8); a1.text(0.25, 0.05, '1:1', color=INK2, fontsize=6)
a1.fill_between(xg, clo, chi, color=BLU, alpha=0.15, lw=0, label='95% confidence band')
a1.plot(xg, law(xg, a), color=BLU, lw=1.3, label='$D_1^{1/3}=D_0^{1/3}+D_*^{1/3}$')
a1.errorbar(d0, d1, xerr=0.1, yerr=0.1, fmt='o', color=BLK, ms=3, capsize=1.5, elinewidth=0.6, label='cross-hole links (±1σ)')
a1.set_xlabel('pre-stimulation log D₀ (m²/s)'); a1.set_ylabel('post-stimulation log D₁ (m²/s)'); a1.set_xlim(-2.7, 0.6); a1.set_ylim(-2.4, 1.0)
a1.legend(fontsize=5.6, loc='upper left'); a1.set_title('a.', loc='left', fontsize=8, weight='bold')
a1.text(0.97, 0.04, f'D* = {Ds*1e3:.1f} × 10⁻³ m²/s\n[{Dlo*1e3:.1f}–{Dhi*1e3:.1f}], rms {rms:.2f} log', transform=a1.transAxes, ha='right', fontsize=5.8, color=INK2)
a2 = ax[1]
a2.fill_between(xg, clo - xg, chi - xg, color=BLU, alpha=0.15, lw=0); a2.plot(xg, law(xg, a) - xg, color=BLU, lw=1.3, label='law, one parameter')
a2.plot(xg, lr.intercept + lr.slope * xg, color=GRY, ls='--', lw=1.0, label=f'regression, slope {lr.slope:.2f}')
a2.plot(d0, d1 - d0, 'o', color='0.75', ms=2.5, mew=0, label='individual links')
edges = np.arange(-2.5, 0.51, 0.5)
for lo_e, hi_e in zip(edges[:-1], edges[1:]):
    m = (d0 >= lo_e) & (d0 < hi_e); k = m.sum()
    if k >= 3:
        y = (d1 - d0)[m]; h = stats.t.ppf(0.975, k - 1) * y.std(ddof=1) / np.sqrt(k)
        a2.errorbar(d0[m].mean(), y.mean(), yerr=h, xerr=[[d0[m].mean() - lo_e], [hi_e - d0[m].mean()]], fmt='o', color=BLK, ms=4, capsize=1.5, elinewidth=0.7)
    elif k: a2.plot(d0[m].mean(), (d1 - d0)[m].mean(), 'o', mfc='white', mec=BLK, mew=0.8, ms=4)
a2.errorbar([], [], yerr=[], fmt='o', color=BLK, ms=4, label='0.5-log bins, mean ± 95% CI')
a2.axhline(0, color='0.85', lw=0.6); a2.set_xlabel('pre-stimulation log D₀ (m²/s)'); a2.set_ylabel('log (D₁/D₀)'); a2.set_xlim(-2.7, 0.6); a2.set_ylim(-0.8, 1.6)
a2.legend(fontsize=5.6, loc='upper right'); a2.set_title('b.', loc='left', fontsize=8, weight='bold')
a3 = ax[2]; r = d1 - law(d0, a); rho, p = stats.spearmanr(np.log10(1 + N), r)
a3.plot(np.log10(1 + N), r, 'o', color=BLK, ms=3); a3.axhline(0, color='0.85', lw=0.6)
a3.axhspan(-0.14, 0.14, color='0.9', lw=0, zorder=0); a3.text(0.62, 0.17, '±1σ test-fit noise', fontsize=5.6, color=INK2)
a3.set_xlabel('path seismicity, log(1+N)'); a3.set_ylabel('residual log D₁ (data − law)')
a3.text(0.03, 0.04, f'Spearman ρ = {rho:.2f}, p = {p:.2f}', transform=a3.transAxes, fontsize=5.8, color=INK2)
a3.set_title('c.', loc='left', fontsize=8, weight='bold')
for x in ax:
    for s_ in ('top', 'right'): x.spines[s_].set_visible(False)
fig.savefig(str(_ROOT / "figures_out") + '/network_D_law.pdf'); fig.savefig(str(_ROOT / "figures_out") + '/network_D_law.png', dpi=300)
print(f'D* {Ds:.5f} [{Dlo:.5f}, {Dhi:.5f}] rms {rms:.3f} rho {rho:.2f} p {p:.2f}')
