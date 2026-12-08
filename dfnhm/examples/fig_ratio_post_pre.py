"""Field-only diagnostic of strengthening vs diversion: ratio R(t) = (dp/Q)_post / (dp/Q)_pre for every interval pair with both curves.
Only times where both curves exceed 3 x their noise sigma (protocol v1.3 field sigma) and t <= min(te_pre, te_post).
a: R(t) for all pairs, colour = field dlog S_app (Theis); b: early vs late ratio per pair (early = first 0.5 decade above noise, late = last 0.3 decade).
Open markers: source INJ1.P1 (rate 50 -> 200 mL/min). Display/descriptive."""
import os, pickle, numpy as np, pandas as pd
diag = pickle.load(open('../../data/rawcri_v12/v12_diag.pkl', 'rb')); F = pd.read_csv('../../data/cri_paired_D_v12.csv'); C = pd.read_csv('../../data/rawcri_v12/v12_curves.csv')
sig = {(r.source, r.obs, r.campaign): r.sigma for r in C.itertuples()}
NM = lambda k: k[:4].upper() + '.' + k[4:].upper(); HL = {('inj1p1', 'inj2p3'), ('inj2p4', 'prp1p2')}
rows, curves = [], {}
for r in F.itertuples():
    g0, g1 = diag.get((f'{r.source}-{r.obs}', 'pre')), diag.get((f'{r.source}-{r.obs}', 'post'))
    if g0 is None or g1 is None: continue
    t0, p0 = np.asarray(g0['tb']), np.asarray(g0['pb']); t1, p1 = np.asarray(g1['tb']), np.asarray(g1['pb'])
    s0, s1 = sig.get((r.source, r.obs, 'pre'), 0.03), sig.get((r.source, r.obs, 'post'), 0.03)
    tmax = min(r.te_pre, r.te_post); tg = np.logspace(0, np.log10(tmax), 120)
    i0 = np.interp(np.log(tg), np.log(t0), p0, left=np.nan, right=np.nan); i1 = np.interp(np.log(tg), np.log(t1), p1, left=np.nan, right=np.nan)
    ok = (i0 > 3 * s0) & (i1 > 3 * s1) & np.isfinite(i0) & np.isfinite(i1)
    if ok.sum() < 8: continue
    tg, R = tg[ok], (i1[ok] / r.Qpost) / (i0[ok] / r.Qpre); lt = np.log10(tg)
    early = np.median(R[lt <= lt[0] + 0.5]); late = np.median(R[lt >= lt[-1] - 0.3])
    curves[(r.source, r.obs)] = (tg, R); rows.append(dict(source=r.source, obs=r.obs, dS=r.dlogS_theis, dD=r.dlogD_theis, early=early, late=late, ratechange=r.Qpre != r.Qpost))
D = pd.DataFrame(rows)
LK = pd.read_csv('../../data/cri_paired_D.csv').groupby('source')[['src_dp_pre', 'src_dp_post', 'Qpre', 'Qpost']].first()
src_ratio = (LK.src_dp_post / LK.Qpost) / (LK.src_dp_pre / LK.Qpre)   # source overpressure per unit rate, post / pre
D['src_ratio'] = D.source.map(src_ratio); D['dlogkap'] = np.log10(D.late / D.src_ratio)   # field change in observer/source pressure share (late)
D.to_csv('figures_out/ratio_post_pre_pairs.csv', index=False)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
plt.rcParams.update({'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'xtick.color': '#8a8a8a', 'ytick.color': '#8a8a8a', 'xtick.labelcolor': 'k', 'ytick.labelcolor': 'k'})
cm = plt.cm.RdBu_r; nrm = TwoSlopeNorm(0, -0.8, 0.8)
fig, ax = plt.subplots(1, 3, figsize=(10.6, 3.7)); fig.subplots_adjust(wspace=0.5); a = ax[0]; a.set_box_aspect(1)
for _, d in D.iterrows():
    tg, R = curves[(d.source, d.obs)]; c = cm(nrm(d.dS)) if np.isfinite(d.dS) else '0.7'; hl = (d.source, d.obs) in HL
    a.plot(tg, R, color=c, lw=1.8 if hl else 0.8, ls='--' if d.ratechange else '-', alpha=1 if hl else 0.85, zorder=3 if hl else 2)
    if hl: a.annotate(f'{NM(d.source)}$\\rightarrow${NM(d.obs)}', (tg[-1], R[-1]), xytext=(-4, 6 if R[-1] < 0.45 else -10), textcoords='offset points', fontsize=5.5, ha='right')
a.axhline(1, color='k', lw=0.6); a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('time (s)', fontsize=6.5); a.set_ylabel('post / pre of $\\Delta$p/Q', fontsize=6.5)
a.set_title('a  ratio post/pre over time, all field pairs', fontsize=7, loc='left'); a.tick_params(labelsize=5.5)
b = ax[1]
for _, d in D.iterrows():
    c = cm(nrm(d.dS)) if np.isfinite(d.dS) else '0.7'
    b.scatter(d.early, d.late, s=40 if (d.source, d.obs) in HL else 22, facecolors='none' if d.ratechange else c, edgecolors=c if d.ratechange else 'k', linewidths=0.9 if d.ratechange else 0.4, zorder=3)
    if (d.source, d.obs) in HL: b.annotate(f'{NM(d.source)}$\\rightarrow${NM(d.obs)}', (d.early, d.late), xytext=(4, 3), textcoords='offset points', fontsize=5.5)
b.axhline(1, color='k', lw=0.6); b.axvline(1, color='k', lw=0.6); b.set_xscale('log'); b.set_yscale('log'); lim = [min(D.early.min(), D.late.min()) * 0.8, max(D.early.max(), D.late.max()) * 1.25]
b.set_xlim(lim); b.set_ylim(lim); b.set_box_aspect(1)
for (x, y, s) in ((0.97, 0.03, 'faster start,\nlower end'), (0.03, 0.03, 'lower\nthroughout'), (0.97, 0.97, 'higher throughout'), (0.03, 0.97, 'slower start, higher end')):
    b.text(x, y, s, transform=b.transAxes, fontsize=5, ha='right' if x > 0.5 else 'left', va='bottom' if y < 0.5 else 'top', color='0.35')
b.set_xlabel('early ratio (first 0.5 decade above noise)', fontsize=6.5); b.set_ylabel('late ratio (last 0.3 decade of window)', fontsize=6.5); b.tick_params(labelsize=5.5)
b.set_title('b  early vs late ratio per pair', fontsize=7, loc='left')
c3 = ax[2]
for _, d in D.iterrows():
    c = cm(nrm(d.dS)) if np.isfinite(d.dS) else '0.7'
    c3.scatter(np.log10(d.src_ratio), d.dlogkap, s=40 if (d.source, d.obs) in HL else 22, facecolors='none' if d.ratechange else c, edgecolors=c if d.ratechange else 'k', linewidths=0.9 if d.ratechange else 0.4, zorder=3)
    if (d.source, d.obs) in HL: c3.annotate(f'{NM(d.source)}$\\rightarrow${NM(d.obs)}', (np.log10(d.src_ratio), d.dlogkap), xytext=(4, 3), textcoords='offset points', fontsize=5.5)
c3.text(0.03, 0.03, 'source post/pre (per unit rate):\n' + '\n'.join(f'{NM(k)}  {v:.2f}' for k, v in sorted(src_ratio.items(), key=lambda kv: kv[1]) if k in set(D.source)),
         transform=c3.transAxes, fontsize=4.8, ha='left', va='bottom', color='0.3', family='monospace')
c3.axhline(0, color='k', lw=0.6); c3.set_xlabel('log source overpressure per unit rate, post/pre', fontsize=6.5); c3.set_ylabel('field $\\Delta$log $\\kappa$ (observer/source share, late)', fontsize=6.5)
c3.set_title('c  source change vs pair share change', fontsize=7, loc='left'); c3.tick_params(labelsize=5.5); c3.set_box_aspect(1)
sm = plt.cm.ScalarMappable(norm=nrm, cmap=cm); cb = fig.colorbar(sm, ax=ax, shrink=0.8, pad=0.02); cb.set_label('field $\\Delta$log S$_{app}$', fontsize=6.5); cb.ax.tick_params(labelsize=5.5)
fig.text(0.45, 0.1, f'{len(D)} field pairs with pre and post curves; only times where both exceed 3$\\sigma$ noise and within both fit windows. Dashed / open: source INJ1.P1 (rate 50$\\rightarrow$200 mL/min).', fontsize=5.5, ha='center')
stem = 'figures_out/ratio_post_pre'; k = 1
while os.path.exists(stem + '.png'): stem = f'figures_out/ratio_post_pre_{k}'; k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
from scipy.stats import spearmanr
m = np.isfinite(D.dS)
print(stem, 'n', len(D), '| rho(late ratio, dS) %.2f' % spearmanr(D.late[m], D.dS[m])[0], '| rho(early ratio, dD) %.2f' % spearmanr(D.early[np.isfinite(D.dD)], D.dD[np.isfinite(D.dD)])[0])
print(D.assign(early=D.early.round(2), late=D.late.round(2)).sort_values('dS').to_string(index=False))
