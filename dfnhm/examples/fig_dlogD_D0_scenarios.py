"""Descriptive (not pre-registered): Delta log D vs log D0 per pair, field vs forward scenarios v9, v11, v12 (site_*_test runs, realisations 27-50,
final snapshot HS1 vs pre state links0) and INV1 (9 G1 realisations, from figures_out/inv1_dlogD_vs_D0.csv). Same 23 field pairs (usable = pre and post fits).
Model D0 = model pre-state apparent D of the pair; median and 10-90 % over realisations.
  python fig_dlogD_D0_scenarios.py -> figures_out/dlogD_vs_D0_scenarios[_k].png/.pdf, _stats.json"""
import os, sys, glob, re, json, pickle, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import analyse_v7 as V
F, K, U = V.F, V.K, V.U
fD0 = np.log10(F.T0 / F.S0).values; fdD = np.log10((F.T1 / F.S1) / (F.T0 / F.S0)).values; held = F.obs.str.startswith('prp').values
OUT = os.path.join(HERE, 'out', 'concept_campaign'); RUNS = {'v9': '_v9_test', 'v11': '_v11_test', 'v12': '_v12_test'}
M = {}
for nm, tag in RUNS.items():
    X = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/patch_[0-9]*.pkl')}
    s = [q for q in sorted(X) if 27 <= q <= 50]
    D0 = np.array([[np.log10(X[q]['links0'][k][1]) if X[q]['links0'][k][0] and X[q]['links0'][k][1] > 0 else np.nan for k in K] for q in s])
    M[nm] = dict(n=len(s), D0=D0, dD=V.arr(X, s, 'HS1', 1))
I = pd.read_csv(os.path.join(HERE, 'figures_out', 'inv1_dlogD_vs_D0.csv')).set_index('pair')
kk = [f'{a}>{b}' for a, b in K]
M['INV1'] = dict(n=9, med0=I.reindex(kk)['inv1_logD0_med'].values, med=I.reindex(kk)['inv1_dlogD_med'].values, p10=I.reindex(kk)['inv1_dlogD_p10'].values, p90=I.reindex(kk)['inv1_dlogD_p90'].values)
for nm in RUNS:
    m = M[nm]; m.update(med0=np.nanmedian(m['D0'], 0), med=np.nanmedian(m['dD'], 0), p10=np.nanpercentile(m['dD'], 10, 0), p90=np.nanpercentile(m['dD'], 90, 0),
                        cov=np.mean(np.isfinite(m['dD']), 0))
def sl(x, y):
    ok = U & np.isfinite(x) & np.isfinite(y); return dict(n=int(ok.sum()), rho=float(spearmanr(x[ok], y[ok])[0]), slope=float(np.polyfit(x[ok], y[ok], 1)[0]))
def ag(y, sel):
    ok = U & sel & np.isfinite(y); x = fdD[ok]; z = y[ok]; return dict(n=int(ok.sum()), rho=float(spearmanr(x, z)[0]), rmse=float(np.sqrt(np.mean((x - z) ** 2))), bias=float(np.mean(z - x)))
S = {'field': sl(fD0, fdD)}
for nm, m in M.items(): S[nm] = dict(n_real=m['n'], trend=sl(m['med0'], m['med']), all=ag(m['med'], np.ones_like(U)), fitted=ag(m['med'], ~held), heldout=ag(m['med'], held))
print(json.dumps(S, indent=1))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'xtick.color': '#8a8a8a', 'ytick.color': '#8a8a8a', 'xtick.labelcolor': 'k', 'ytick.labelcolor': 'k'})
names = ['v9', 'v11', 'v12', 'INV1']; COL = {'v9': '#1f77b4', 'v11': '#2ca02c', 'v12': '#9467bd', 'INV1': '#d62728'}
fig, ax = plt.subplots(2, 4, figsize=(7.6, 4.7), sharey='row', gridspec_kw=dict(wspace=0.12, hspace=0.62))
allv = np.r_[fdD[U], np.concatenate([M[n]['p10'][U] for n in names]), np.concatenate([M[n]['p90'][U] for n in names])]
L = [np.nanmin(allv) - 0.1, np.nanmax(allv) + 0.1]
xs = np.r_[fD0[U], np.concatenate([M[n]['med0'][U] for n in names])]; XL = [np.nanmin(xs) - 0.15, np.nanmax(xs) + 0.15]
def trend(a, x, y, c, ls):
    ok = U & np.isfinite(x) & np.isfinite(y); p = np.polyfit(x[ok], y[ok], 1); xx = np.array([x[ok].min(), x[ok].max()]); a.plot(xx, np.polyval(p, xx), color=c, lw=0.8, ls=ls)
for j, nm in enumerate(names):
    m = M[nm]; c = COL[nm]; x, y = m['med0'], m['med']
    a = ax[0, j]; a.plot(fD0[U], fdD[U], 'o', ms=2.8, color='0.8', zorder=0); trend(a, fD0, fdD, '0.55', '--')
    a.vlines(x[U], m['p10'][U], m['p90'][U], color=c, lw=0.6, alpha=0.45)
    a.plot(x[U & ~held], y[U & ~held], 'o', ms=3.2, color=c); a.plot(x[U & held], y[U & held], 's', ms=3.6, mfc='none', mec=c)
    trend(a, x, y, c, '-'); a.axhline(0, color='0.85', lw=0.6, zorder=0); a.set_xlim(XL); a.set_ylim(L); a.set_box_aspect(1)
    t = S[nm]['trend']; a.set_title(f'{"abcd"[j]}  {nm} ({m["n"]} real.)\n$\\rho$ {t["rho"]:+.2f}, slope {t["slope"]:+.2f}', fontsize=6.3, loc='left')
    a.set_xlabel('log D$_0$ (m$^2$/s)', fontsize=6.3); a.tick_params(labelsize=5.8)
    a = ax[1, j]; a.vlines(fdD[U], m['p10'][U], m['p90'][U], color=c, lw=0.6, alpha=0.45)
    a.plot(fdD[U & ~held], y[U & ~held], 'o', ms=3.2, color=c); a.plot(fdD[U & held], y[U & held], 's', ms=3.6, mfc='none', mec=c)
    a.plot(L, L, color='0.3', lw=0.6); a.axhline(0, color='0.88', lw=0.5, zorder=0); a.axvline(0, color='0.88', lw=0.5, zorder=0)
    a.set_xlim(L); a.set_ylim(L); a.set_box_aspect(1); a.tick_params(labelsize=5.8); a.set_xlabel('field $\\Delta$log D', fontsize=6.3)
    f, h = S[nm]['fitted'], S[nm]['heldout']
    a.set_title(f'{"efgh"[j]}  per pair\n$\\rho$ {S[nm]["all"]["rho"]:+.2f}, RMSE {S[nm]["all"]["rmse"]:.2f} (PRP {h["rmse"]:.2f})', fontsize=6.3, loc='left')
ax[0, 0].set_ylabel('$\\Delta$log D = log(D$_{post}$/D$_0$)', fontsize=6.3); ax[1, 0].set_ylabel('model $\\Delta$log D', fontsize=6.3)
fs = S['field']
fig.text(0.5, 0.005, f'Grey: field (n {fs["n"]}, $\\rho$ {fs["rho"]:+.2f}, slope {fs["slope"]:+.2f}, dashed trend). Dots: pairs with fitted/IN-SAMPLE role in INV1; squares: PRP pairs (held out in INV1). '
         'Bars 10-90 % over realisations. v9-v12: forward stimulation scenarios (not fitted); INV1: inverted.', fontsize=5, ha='center')
stem = os.path.join(HERE, 'figures_out', 'dlogD_vs_D0_scenarios'); k = 1
while os.path.exists(stem + '.png'): stem = os.path.join(HERE, 'figures_out', f'dlogD_vs_D0_scenarios_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
json.dump(S, open(stem + '_stats.json', 'w'), indent=1); print('written', stem)
