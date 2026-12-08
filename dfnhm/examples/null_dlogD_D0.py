"""Noise/design null for the field trend Delta log D vs log D0 (pre-registered 8 Dec 2026 ~03:30, Docs log; committed before any result was read).
Statistic: OLS slope b and Spearman rho of y = dlogD_theis on x = log10(D0), 23 usable pairs (pre and post Theis fits).
H0: the true Delta log D is independent of the true log D0. Pairs: x_t = x shrunk to var(x) - mean(s_pre^2); y_t = d_i + u_i, u_i iid N(0, s_u^2) with
s_u^2 = max(var(y) - var(d) - mean(s_pre^2 + s_post^2), 0.01^2). Observed = true + Gaussian fit noise: x = x_t + e0, y = y_t + e1 - e0 (shared pre error).
Noise levels: N1 formal (s = theis_ci/1.96 per pair and campaign); N2 = N1 (+) 0.1 model floor (as INV1) in quadrature; N3 sweep of a common s = 0..0.5.
Design: d_i = 0 (noise only) or d_i = INV1 no-change median per pair (test-design shift: rates/windows only; inv1_dlogD_vs_D0.csv).
p = fraction of null draws with b <= b_obs (one-sided, negative trend). 20000 draws, rng 20261208.
Decision: ROBUST if p < 0.05 under N1 and N2 for both design choices and the break-even s (smallest s in N3 with p >= 0.05, noise only) >= 0.2;
NOT ROBUST if p >= 0.05 under N2 (either design) or break-even s < 0.1; otherwise FRAGILE.
  python null_dlogD_D0.py -> figures_out/null_dlogD_D0[_k].json/.png"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__))
F = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'cri_paired_D_v12.csv')); F = F[F.usable.astype(bool)].reset_index(drop=True)
x = np.log10(F.D0.values); y = F.dlogD_theis.values; n = len(F)
assert np.allclose(x, np.log10(F.T0 / F.S0), atol=1e-6) and np.allclose(y, np.log10(F.D1 / F.D0), atol=1e-6)
s0f, s1f = F.theis_ci_pre.values / 1.96, F.theis_ci_post.values / 1.96
I = pd.read_csv(os.path.join(HERE, 'figures_out', 'inv1_dlogD_vs_D0.csv')).set_index('pair'); dsg = I.reindex([f'{a}>{b}' for a, b in zip(F.source, F.obs)]).nochange_dlogD_med.values
assert np.all(np.isfinite(dsg))
b_obs = np.polyfit(x, y, 1)[0]; r_obs = spearmanr(x, y)[0]
rng = np.random.default_rng(20261208); NREP = 20000
def null(s0, s1, d):
    s0 = np.broadcast_to(s0, n); s1 = np.broadcast_to(s1, n)
    vx = max(np.var(x) - np.mean(s0 ** 2), 1e-4); xt = x.mean() + (x - x.mean()) * np.sqrt(vx / np.var(x))
    su = np.sqrt(max(np.var(y) - np.var(d) - np.mean(s0 ** 2 + s1 ** 2), 1e-4))
    B, R = np.empty(NREP), np.empty(NREP)
    for k in range(NREP):
        e0, e1 = rng.normal(0, s0), rng.normal(0, s1); X = xt + e0; Y = d + rng.normal(0, su, n) + e1 - e0
        B[k] = np.polyfit(X, Y, 1)[0]; R[k] = spearmanr(X, Y)[0]
    return dict(p_slope=float(np.mean(B <= b_obs)), p_rho=float(np.mean(R <= r_obs)), slope_null_median=float(np.median(B)), slope_null_p05=float(np.percentile(B, 5)),
                rho_null_median=float(np.median(R)), s_u=float(su))
out = dict(n=n, slope_obs=float(b_obs), rho_obs=float(r_obs), formal_sigma_median=dict(pre=float(np.median(s0f)), post=float(np.median(s1f))))
for dn, d in (('noise_only', np.zeros(n)), ('design', dsg)):
    out[f'N1_{dn}'] = null(s0f, s1f, d); out[f'N2_{dn}'] = null(np.sqrt(s0f ** 2 + 0.01), np.sqrt(s1f ** 2 + 0.01), d)
sw = np.round(np.arange(0, 0.501, 0.025), 3); out['N3'] = {f'{s:g}': null(np.sqrt(s0f ** 2 + s ** 2), np.sqrt(s1f ** 2 + s ** 2), np.zeros(n)) for s in sw}
out['N3_design'] = {f'{s:g}': null(np.sqrt(s0f ** 2 + s ** 2), np.sqrt(s1f ** 2 + s ** 2), dsg) for s in sw}
be = [s for s in sw if out['N3'][f'{s:g}']['p_slope'] >= 0.05]; out['break_even_sigma'] = float(min(be)) if be else None
beD = [s for s in sw if out['N3_design'][f'{s:g}']['p_slope'] >= 0.05]; out['break_even_sigma_design'] = float(min(beD)) if beD else None
p1 = [out[f'N1_{d}']['p_slope'] for d in ('noise_only', 'design')]; p2 = [out[f'N2_{d}']['p_slope'] for d in ('noise_only', 'design')]; B = out['break_even_sigma']
if max(p2) >= 0.05 or (B is not None and B < 0.1): v = 'NOT ROBUST'
elif max(p1) < 0.05 and max(p2) < 0.05 and (B is None or B >= 0.2): v = 'ROBUST'
else: v = 'FRAGILE'
out['verdict'] = v
stem = os.path.join(HERE, 'figures_out', 'null_dlogD_D0'); k = 1
while os.path.exists(stem + '.json'): stem = os.path.join(HERE, 'figures_out', f'null_dlogD_D0_{k}'); k += 1
json.dump(out, open(stem + '.json', 'w'), indent=1)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7})
fig, ax = plt.subplots(1, 2, figsize=(6.0, 2.7), gridspec_kw=dict(wspace=0.35))
for key, c, lab in (('N3', 'k', 'noise only'), ('N3_design', '#d62728', 'noise + test design')):
    ax[0].plot(sw, [out[key][f'{s:g}']['p_slope'] for s in sw], 'o-', ms=2.5, lw=0.9, color=c, label=lab)
    ax[1].plot(sw, [out[key][f'{s:g}']['slope_null_median'] for s in sw], 'o-', ms=2.5, lw=0.9, color=c, label=f'{lab} (null median)')
    ax[1].fill_between(sw, [out[key][f'{s:g}']['slope_null_p05'] for s in sw], [out[key][f'{s:g}']['slope_null_median'] for s in sw], color=c, alpha=0.08, lw=0)
ax[0].axhline(0.05, color='0.6', lw=0.6, ls='--'); ax[0].set_ylabel('p (null slope $\\leq$ observed)', fontsize=6.5); ax[0].set_ylim(0, None)
ax[1].axhline(b_obs, color='#1f77b4', lw=0.9, label=f'field slope {b_obs:+.2f}'); ax[1].set_ylabel('slope of $\\Delta$log D on log D$_0$', fontsize=6.5)
for a in ax: a.axvline(0.1, color='0.8', lw=0.6); a.set_xlabel('extra fit error $\\sigma$ (log$_{10}$ D, per campaign)', fontsize=6.5); a.tick_params(labelsize=6); a.legend(fontsize=5); a.set_box_aspect(1)
ax[0].set_title(f'a  significance   (verdict: {v})', fontsize=6.5, loc='left'); ax[1].set_title('b  slope expected without a true trend (median, 5 %)', fontsize=6.5, loc='left')
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
print('written', stem)
