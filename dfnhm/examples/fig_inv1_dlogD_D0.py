"""INV1 (descriptive, not a pre-registered test): change in apparent diffusivity per pair, Delta log D = log(D_post/D_pre), vs pre-stimulation D0.
Field: Theis D = T/S (protocol v1.3), pairs with pre and post fits. Model: the same Theis fit on simulated curves; per realisation the lowest-cost
stage-1 start (pre) and stage 1 + lowest-cost stage-2 start (post); ensemble = G1-passing realisations (summary JSON 'used'); median and 10-90 %.
No-change reference: stage-1 state run with the post rates and windows (test-design effect only).
  python fig_inv1_dlogD_D0.py -> figures_out/inv1_dlogD_vs_D0[_k].png/.pdf and .csv"""
import os, sys, json, glob, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_inv1_field as RF
OUT = os.path.join(HERE, 'out', 'inv1_field')
used = json.load(open(os.path.join(HERE, 'figures_out', 'inv1_field_summary.json')))['G1']['used']
F = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'cri_paired_D_v12.csv')); F = F[np.isfinite(F.T0) & np.isfinite(F.T1)].reset_index(drop=True)
keys = [f'{r.source}>{r.obs}' for r in F.itertuples()]
fD0 = np.log10(F.T0 / F.S0).values; fdD = np.log10((F.T1 / F.S1) / (F.T0 / F.S0)).values; held = F.obs.str.startswith('prp').values
g = lambda d, q: d[q] if (d is not None and d.get(q) is not None and np.isfinite(d[q])) else np.nan
best = lambda pre: min((json.load(open(f)) for f in glob.glob(os.path.join(OUT, pre + '_*.json'))), key=lambda r: r['cost'])
mD0, mdD, ndD = [], [], []
for sd in used:
    b1, b2 = best(f'main1_r{sd}'), best(f'main2_r{sd}')
    f0n = RF.model_feats(sd, 'post2', np.zeros(18), np.array(b1['x']))
    a = np.array([g(b1['features'].get(k), 'logT') - g(b1['features'].get(k), 'logS') for k in keys])
    b = np.array([g(b2['features'].get(k), 'logT') - g(b2['features'].get(k), 'logS') for k in keys])
    n = np.array([f0n[(r.source, r.obs)]['logT'] - f0n[(r.source, r.obs)]['logS'] for r in F.itertuples()])
    mD0.append(a); mdD.append(b - a); ndD.append(n - a)
mD0, mdD, ndD = map(np.array, (mD0, mdD, ndD))
q = lambda X, p: np.nanpercentile(X, p, axis=0)
T = pd.DataFrame(dict(pair=keys, held_out=held, field_logD0=fD0, field_dlogD=fdD, inv1_logD0_med=q(mD0, 50), inv1_dlogD_med=q(mdD, 50), inv1_dlogD_p10=q(mdD, 10),
                      inv1_dlogD_p90=q(mdD, 90), nochange_dlogD_med=q(ndD, 50), n_real=np.sum(np.isfinite(mdD), axis=0)))
def stats(x, y):
    ok = np.isfinite(x) & np.isfinite(y); s = np.polyfit(x[ok], y[ok], 1)[0]; return dict(n=int(ok.sum()), rho=float(spearmanr(x[ok], y[ok])[0]), slope=float(s))
S = dict(used=used, field=stats(fD0, fdD), inv1=stats(T.inv1_logD0_med.values, T.inv1_dlogD_med.values), nochange=stats(T.inv1_logD0_med.values, T.nochange_dlogD_med.values))
for nm, m in (('all', np.ones(len(T), bool)), ('fitted', ~held), ('heldout', held)):
    x, y = T.field_dlogD.values[m], T.inv1_dlogD_med.values[m]; ok = np.isfinite(x) & np.isfinite(y)
    S[f'agree_{nm}'] = dict(n=int(ok.sum()), rho=float(spearmanr(x[ok], y[ok])[0]), rmse=float(np.sqrt(np.mean((x[ok] - y[ok]) ** 2))))
    y0 = T.nochange_dlogD_med.values[m]; ok0 = np.isfinite(x) & np.isfinite(y0); S[f'agree_nochange_{nm}'] = dict(rmse=float(np.sqrt(np.mean((x[ok0] - y0[ok0]) ** 2))))
print(json.dumps(S, indent=1))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'xtick.color': '#8a8a8a', 'ytick.color': '#8a8a8a', 'xtick.labelcolor': 'k', 'ytick.labelcolor': 'k'})
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.75), gridspec_kw=dict(wspace=0.38))
C = '#d62728'
def trend(a, x, y, c, ls):
    ok = np.isfinite(x) & np.isfinite(y); p = np.polyfit(x[ok], y[ok], 1); xx = np.array([np.nanmin(x), np.nanmax(x)]); a.plot(xx, np.polyval(p, xx), color=c, lw=0.8, ls=ls)
a = ax[0]
a.plot(fD0[~held], fdD[~held], 'o', ms=3.5, color='k', label='fitted pairs'); a.plot(fD0[held], fdD[held], 's', ms=4, mfc='none', mec='k', label='held-out PRP pairs')
trend(a, fD0, fdD, 'k', '-'); a.set_title(f'a  field   (n {S["field"]["n"]}, $\\rho$ {S["field"]["rho"]:+.2f}, slope {S["field"]["slope"]:+.2f})', fontsize=6.5, loc='left')
a = ax[1]; x = T.inv1_logD0_med.values; y = T.inv1_dlogD_med.values
a.plot(fD0, fdD, 'o', ms=3, color='0.82', zorder=0, label='field')
a.vlines(x, T.inv1_dlogD_p10, T.inv1_dlogD_p90, color=C, lw=0.6, alpha=0.5)
a.plot(x[~held], y[~held], 'o', ms=3.5, color=C, label='INV1, fitted pairs'); a.plot(x[held], y[held], 's', ms=4, mfc='none', mec=C, label='INV1, held-out')
a.plot(x, T.nochange_dlogD_med, '_', color='0.45', ms=6, mew=1.1, label='no change (test design)')
trend(a, x, y, C, '-'); trend(a, x, T.nochange_dlogD_med.values, '0.45', '--')
a.set_title(f'b  INV1, {len(used)} realisations  ($\\rho$ {S["inv1"]["rho"]:+.2f}, slope {S["inv1"]["slope"]:+.2f})', fontsize=6.5, loc='left')
for a in ax[:2]:
    a.axhline(0, color='0.85', lw=0.6, zorder=0); a.set_xlabel('log D$_0$ (m$^2$/s), pre-stimulation', fontsize=6.5); a.tick_params(labelsize=6)
ax[0].set_ylabel('$\\Delta$log D = log(D$_{post}$/D$_0$)', fontsize=6.5)
lo = min(ax[0].get_ylim()[0], ax[1].get_ylim()[0]); hi = max(ax[0].get_ylim()[1], ax[1].get_ylim()[1])
xl = (min(ax[0].get_xlim()[0], ax[1].get_xlim()[0]), max(ax[0].get_xlim()[1], ax[1].get_xlim()[1]))
for a in ax[:2]: a.set_ylim(lo, hi); a.set_xlim(xl)
ax[1].set_yticklabels([]); ax[0].legend(fontsize=5, loc='upper right'); ax[1].legend(fontsize=4.8, loc='upper right')
a = ax[2]; fx = T.field_dlogD.values
a.vlines(fx, T.inv1_dlogD_p10, T.inv1_dlogD_p90, color=C, lw=0.6, alpha=0.5)
a.plot(fx[~held], y[~held], 'o', ms=3.5, color=C, label=f'fitted (n {S["agree_fitted"]["n"]}, $\\rho$ {S["agree_fitted"]["rho"]:+.2f}, RMSE {S["agree_fitted"]["rmse"]:.2f})')
a.plot(fx[held], y[held], 's', ms=4, mfc='none', mec=C, label=f'held-out (n {S["agree_heldout"]["n"]}, $\\rho$ {S["agree_heldout"]["rho"]:+.2f}, RMSE {S["agree_heldout"]["rmse"]:.2f})')
a.plot(fx, T.nochange_dlogD_med, '_', color='0.45', ms=6, mew=1.1, label=f'no change (RMSE {S["agree_nochange_all"]["rmse"]:.2f})')
L = [min(lo, np.nanmin(fx)), max(hi, np.nanmax(fx))]; a.plot(L, L, color='#1f77b4', lw=0.7); a.set_xlim(L); a.set_ylim(L); a.set_aspect('equal')
a.axhline(0, color='0.85', lw=0.6, zorder=0); a.axvline(0, color='0.85', lw=0.6, zorder=0)
a.set_xlabel('field $\\Delta$log D', fontsize=6.5); a.set_ylabel('INV1 $\\Delta$log D', fontsize=6.5, labelpad=1); a.tick_params(labelsize=6); a.legend(fontsize=4.6, loc='upper left')
a.set_title('c  model vs field per pair', fontsize=6.5, loc='left')
for a in ax[:2]: a.set_box_aspect(1)
fig.text(0.5, -0.06, 'Bars: 10-90 % over realisations. Fitted pairs: in-sample (their pre and post log T, log S were fitted). Descriptive; stage 2 R1 says EXTEND, so the ensemble is not final.', fontsize=5.2, ha='center')
stem = os.path.join(HERE, 'figures_out', 'inv1_dlogD_vs_D0'); k = 1
while os.path.exists(stem + '.png'): stem = os.path.join(HERE, 'figures_out', f'inv1_dlogD_vs_D0_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
T.to_csv(stem + '.csv', index=False); json.dump(S, open(stem + '_stats.json', 'w'), indent=1); print('written', stem)
