import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os
"""log(D/D0) vs log D0: field cross-hole links vs site-specific DFN. Colour scheme of the pulse-test figure (final_fit.py):
field black circles, model blue (open squares / 16-84% band), regression grey dashed; null in orange."""
import glob, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
BLK, BLU, ORG, GRY = '#1a1a1a', '#257de0', '#f47230', '0.55'
INK, INK2 = '#222222', '#6b6b6b'   # axis style of the pulse-test figures (aperture_model_fig.py)
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.labelcolor': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.fontsize': 5.8, 'legend.frameon': False})
P = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D.csv'); K = list(zip(P.source, P.obs)); rng = np.random.default_rng(1); NOISE = 0.15
def load(m):
    import re
    R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'out/concept_campaign/site{os.environ.get('SITE_TAG', '_v3')}_parts/{m}_[0-9]*.pkl')}
    out = []
    for s in sorted(R):
        L0, L1 = R[s]['links0'], R[s]['snaps']['HS1']['links']
        d = np.array([(L0[k][1], L1[k][1]) for k in K if L0[k][0] and L1[k][0] and L0[k][1] > 0 and L1[k][1] > 0])
        if len(d) >= 8: out.append(np.c_[np.log10(d[:, 0]), np.log10(d[:, 1] / d[:, 0])])
    return out
E, Rr = load('events'), load('events_rot')
fit = lambda d: np.polyfit(d[:, 0], d[:, 1], 1)
sE = np.array([fit(d)[0] for d in E]); sR = np.array([fit(d)[0] for d in Rr]); sN = np.array([fit(d + rng.normal(0, NOISE, d.shape) * [1, np.sqrt(2)])[0] for d in E])
fx, fy = np.log10(P.D0.values), np.log10(P.D1 / P.D0).values; n = len(fx); lr = stats.linregress(fx, fy); tq = stats.t.ppf(0.975, n - 2)
ci_s = (lr.slope - tq * lr.stderr, lr.slope + tq * lr.stderr)
def ols_band(x, y, xg):
    b, a = np.polyfit(x, y, 1); r = y - (a + b * x); s = np.sqrt(np.sum(r ** 2) / (len(x) - 2)); sxx = np.sum((x - x.mean()) ** 2)
    se = s * np.sqrt(1 / len(x) + (xg - x.mean()) ** 2 / sxx); t = stats.t.ppf(0.975, len(x) - 2); return a + b * xg, a + b * xg - t * se, a + b * xg + t * se
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.9), layout='constrained')
a = ax[0]; xg = np.linspace(fx.min() - 0.1, fx.max() + 0.1, 100); m_, lo_, hi_ = ols_band(fx, fy, xg)
a.fill_between(xg, lo_, hi_, color=GRY, alpha=0.18, lw=0, label='95% confidence band')
a.plot(xg, m_, color=GRY, ls='--', lw=1.0, label=f'regression, slope {lr.slope:.2f} [{ci_s[0]:.2f}, {ci_s[1]:.2f}]')
a.plot(fx, fy, 'o', color='0.75', ms=2.5, mew=0, label='individual links')
edges = np.arange(-2.5, 0.51, 0.5); bc = []
for lo_e, hi_e in zip(edges[:-1], edges[1:]):
    m = (fx >= lo_e) & (fx < hi_e); k = m.sum()
    if k == 0: continue
    xm, ym = fx[m].mean(), fy[m].mean(); h = stats.t.ppf(0.975, k - 1) * fy[m].std(ddof=1) / np.sqrt(k) if k >= 3 else np.nan
    bc.append((xm, ym, h, k, lo_e, hi_e))
bc = np.array(bc); ok3 = bc[:, 3] >= 3
a.errorbar(bc[ok3, 0], bc[ok3, 1], yerr=bc[ok3, 2], xerr=[bc[ok3, 0] - bc[ok3, 4], bc[ok3, 5] - bc[ok3, 0]], fmt='o', color=BLK, ms=4.5, capsize=2, elinewidth=0.8, label='0.5-log bins, mean ± 95% CI')
a.plot(bc[~ok3, 0], bc[~ok3, 1], 'o', mfc='white', mec=BLK, mew=0.9, ms=4.5, label='bins with n < 3')
for x_, y_, h_, k_, *_ in bc: a.annotate(f'n={int(k_)}', (x_, y_ + (h_ if np.isfinite(h_) else 0)), xytext=(0, 3), textcoords='offset points', ha='center', fontsize=5.5, color=INK2)
print('bins', np.round(bc[:, [0, 1, 2, 3]], 2).tolist())
a.axhline(0, color='0.85', lw=0.6); a.set_xlabel('pre-stimulation log D₀ (m²/s)'); a.set_ylabel('log (D/D₀)')
a.text(0.02, 0.03, f'n = {n}, r = {lr.rvalue:.2f}, p = {lr.pvalue:.1g}', transform=a.transAxes, fontsize=6, color=INK2)
a.set_ylim(-0.7, 2.05); a.legend(fontsize=5.6, loc='upper right'); a.set_title('a.', loc='left', fontsize=8, weight='bold')
a = ax[1]; X = np.vstack(E); xg2 = np.linspace(np.percentile(X[:, 0], 1), np.percentile(X[:, 0], 99), 100)
CC = np.array([np.polyval(fit(d), xg2) for d in E])
a.scatter(X[:, 0], X[:, 1], s=1.5, color=BLU, alpha=0.12, lw=0, label='model links')
a.fill_between(xg2, *np.percentile(CC, [16, 84], 0), color=BLU, alpha=0.15, lw=0, label='per-network fits, 16–84%')
mb = np.median(CC, 0); a.plot(xg2, mb, color=BLU, lw=1.3, label=f'median fit, slope {np.median(sE):.2f} [{np.percentile(sE, 16):.2f}, {np.percentile(sE, 84):.2f}]')
a.plot(xg, m_, color=GRY, ls='--', lw=1.0, label='field regression (a)')
a.axhline(0, color='0.85', lw=0.6); a.set_xlabel('pre-stimulation log D₀ (m²/s), model'); a.set_ylabel('log (D/D₀)')
a.legend(fontsize=5.6, loc='upper right'); a.set_title('b.', loc='left', fontsize=8, weight='bold')
a = ax[2]; bins = np.linspace(-1.2, 0.6, 37)
a.axvspan(*ci_s, color=GRY, alpha=0.18, lw=0, label=f'field, 95% CI [{ci_s[0]:.2f}, {ci_s[1]:.2f}]'); a.axvline(lr.slope, color=GRY, ls='--', lw=1.0)
a.hist(sE, bins, color=BLU, alpha=0.45, label=f'real event locations ({np.median(sE):.2f})')
a.hist(sR, bins, histtype='step', color=ORG, lw=1.1, label=f'rotated clouds, null ({np.median(sR):.2f})')
a.hist(sN, bins, histtype='step', color=BLU, lw=0.9, ls='--', label=f'real + {NOISE} log noise ({np.median(sN):.2f})')
a.set_ylim(0, a.get_ylim()[1] * 1.45); a.set_xlabel('slope of log(D/D₀) vs log D₀'); a.set_ylabel('number of networks')
a.legend(fontsize=5.6, loc='upper left'); a.set_title('c.', loc='left', fontsize=8, weight='bold')
for a in ax:
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
fig.savefig(str(_ROOT / "figures_out") + f'/site_D_slope{os.environ.get('SITE_TAG', '_v3')}.png', dpi=300); fig.savefig(str(_ROOT / "figures_out") + f'/site_D_slope{os.environ.get('SITE_TAG', '_v3')}.pdf')
print(f'field slope {lr.slope:.2f} 95% CI {ci_s[0]:.2f}..{ci_s[1]:.2f} p {lr.pvalue:.4f} | model median {np.median(sE):.2f} 16-84 {np.percentile(sE,16):.2f}..{np.percentile(sE,84):.2f} | null {np.median(sR):.2f} | in field CI: events {np.mean((sE>=ci_s[0])&(sE<=ci_s[1])):.2f} null {np.mean((sR>=ci_s[0])&(sR<=ci_s[1])):.2f}')
