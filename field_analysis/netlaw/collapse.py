"""One-mechanism collapse: interval transmissivity (6 injection intervals) and link diffusivity (36 cross-hole links) on a single
dimensionless curve, log(X1/X0) = 3 log10(1 + (X0/X*)^(-1/3)), X* fitted separately at each scale."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar
INK, INK2, BLK, BLU = '#222222', '#6b6b6b', '#1a1a1a', '#257de0'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.frameon': False})
A = pd.read_csv(str(_ROOT / "data") + '/aperture_all_intervals.csv', index_col=0); A = A.loc[['inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1']]
t0, t1 = A.logk0 - A.dk, A.logk1 - A.dk                                    # log10 interval T (m2/s)
P = pd.read_csv('netlaw_links.csv'); d0, d1 = np.log10(P.D0.values), np.log10(P.D1.values)
law = lambda x0, a: 3 * np.log10(10 ** (x0 / 3) + a)
fit = lambda x0, x1: 10 ** minimize_scalar(lambda la: np.sum((x1 - law(x0, 10 ** la)) ** 2), bounds=(-8, 2), method='bounded').x
aT, aD = fit(t0.values, t1.values), fit(d0, d1); Ts, Ds = aT ** 3, aD ** 3
xT, yT = t0 - np.log10(Ts), t1 - t0; xD, yD = d0 - np.log10(Ds), d1 - d0
g = np.linspace(-2.6, 3.5, 200); curve = 3 * np.log10(1 + 10 ** (-g / 3))
rT = np.sqrt(np.mean((yT - 3 * np.log10(1 + 10 ** (-xT / 3))) ** 2)); rD = np.sqrt(np.mean((yD - 3 * np.log10(1 + 10 ** (-xD / 3))) ** 2))
fig, ax = plt.subplots(figsize=(3.5, 3.0), layout='constrained')
ax.plot(g, curve, color=INK, lw=1.2, label='$X_1/X_0=[1+(X_*/X_0)^{1/3}]^3$')
ax.plot(xD, yD, 'o', color=BLU, ms=3.5, alpha=0.8, mew=0, label=f'cross-hole links, X = D (n = {len(xD)}, rms {rD:.2f})')
ax.plot(xT, yT, 's', mfc='white', mec=BLK, mew=1.0, ms=5.5, label=f'injection intervals, X = T (n = {len(xT)}, rms {rT:.2f})')
OFF = dict(inj1p1=(5, 4), inj1p4=(-14, -11))
for k, x, y in zip(A.index, xT, yT): ax.annotate(k.upper().replace('P', '.P'), (x, y), xytext=OFF.get(k, (5, 2)), textcoords='offset points', fontsize=5.5, color=INK2)
ax.axhline(0, color='0.85', lw=0.6); ax.set_xlim(-2.6, 3.4); ax.set_ylim(-0.7, 2.9)
ax.set_xlabel('log (X₀ / X*)   — initial state relative to increment'); ax.set_ylabel('log (X₁ / X₀)')
ax.legend(fontsize=5.6, loc='upper right', bbox_to_anchor=(1.0, 1.02)); [ax.spines[s].set_visible(False) for s in ('top', 'right')]
fig.savefig(str(_ROOT / "figures_out") + '/collapse_interval_link.pdf'); fig.savefig(str(_ROOT / "figures_out") + '/collapse_interval_link.png', dpi=300)
print(f'T* = {Ts:.2e} m2/s (rms {rT:.2f}) | D* = {Ds:.2e} m2/s (rms {rD:.2f}) | x-range intervals {xT.min():.1f}..{xT.max():.1f}, links {xD.min():.1f}..{xD.max():.1f}')
