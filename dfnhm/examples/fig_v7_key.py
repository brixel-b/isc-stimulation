"""PROTOCOL v7 key figures (update after all ensembles, 3 Dec 2026). Field: link table v12 (Theis, v1.3, usable links). Model: v13 fits.
Fig A v7_null: (a) per-network real vs rotated, main ensemble; (b) all v7 ensembles; (c) cumulative path over the six stimulations.
Fig B v7_links: per-link model vs field dlogD (main ensemble)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import analyse_v7 as V
BLK, BLU, ORG, GRY, INK2 = '#1a1a1a', '#257de0', '#f47230', '0.6', '#6b6b6b'
plt.rcParams.update({'font.size': 7.5, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False})
U, fD = V.U, V.fD; FIG = str(_ROOT / 'figures_out')
fu = fD[U]; rng = np.random.default_rng(0); fb = [np.mean(rng.choice(fu, len(fu))) for _ in range(4000)]; flo, fhi = np.percentile(fb, [2.5, 97.5]); fm = fu.mean()
def net_means(tag):
    m = V.MODE.get(tag, 'events'); E, R = V.load(tag, m), V.load(tag, m + '_rot'); s = sorted(set(E) & set(R))
    if len(s) < 2: raise ValueError(tag)
    AE, AR = V.arr(E, s, 'HS1', 1), V.arr(R, s, 'HS1', 1)
    return s, AE, AR, np.nanmean(AE[:, U], 1), np.nanmean(AR[:, U], 1), E, R
s, AE, AR, xe, xr, E, R = net_means('_v7_main')
fig, ax = plt.subplots(1, 3, figsize=(8.6, 3.2), gridspec_kw=dict(width_ratios=[1, 1.45, 1], wspace=0.95))
a = ax[0]; lim = (min(xe.min(), xr.min()) - 0.05, max(xe.max(), xr.max()) + 0.05)
a.plot(lim, lim, color='0.85', lw=0.6); a.scatter(xr, xe, s=9, color=BLU, edgecolor='white', lw=0.3)
a.axhspan(flo, fhi, color='0.9', lw=0); a.axhline(fm, color=BLK, lw=0.8, ls='--')
a.set_xlabel('rotated clouds:\nmean Δlog D per network'); a.set_ylabel('catalogue clouds: mean Δlog D per network'); a.set_xlim(lim); a.set_ylim(lim)
ok_ = np.isfinite(xe) & np.isfinite(xr); a.text(0.04, 0.96, f'main ensemble\n{int(np.sum(xe[ok_] > xr[ok_]))}/{ok_.sum()} networks above 1:1', transform=a.transAxes, va='top', fontsize=6.5)
a.text(lim[1] - 0.02, fm + 0.03, 'field mean ± 95 % CI', va='bottom', ha='right', fontsize=6)
# b: all ensembles
order = ['_v7_main', '_v7_s2', '_v7_s3', '_v7_s4', '_v7_s5', '_v7_s6', '_v7_v6set', '_v7_L120', '_v7_d61', '_v7_d110', '_v7_ev2', '_v7_noflow', '_v7_match', '_v7_A',
         '_v7_sparse', '_v7_dense', '_v7_long', '_v7_short', '_v7_semicorr', '_v7_above']
short = {'_v7_main': 'main (48 nets)', '_v7_s2': 'calib. alt 2', '_v7_s3': 'calib. alt 3', '_v7_s4': 'calib. alt 4', '_v7_s5': 'calib. alt 5', '_v7_s6': 'calib. alt 6', '_v7_v6set': 'v6 setting',
         '_v7_L120': 'domain 120 m', '_v7_d61': 'δ 61 µm', '_v7_d110': 'δ 110 µm', '_v7_ev2': 'event dist. 2 m', '_v7_noflow': 'no-flow edge', '_v7_match': 'source Δp matched', '_v7_A': 'rule A (host)',
         '_v7_sparse': 'sparse', '_v7_dense': 'dense', '_v7_long': 'long fractures', '_v7_short': 'short fractures', '_v7_semicorr': 'semicorrelated', '_v7_above': 'above threshold'}
a = ax[1]; rows = []
for i, t in enumerate(order):
    try: _, _, _, e, r, _, _ = net_means(t)
    except Exception: continue
    y = len(order) - i; rows.append((t, np.nanmedian(e), np.nanmedian(r), int(np.sum((e > r) & np.isfinite(e) & np.isfinite(r))), int(np.sum(np.isfinite(e) & np.isfinite(r)))))
    for v, c, dy in ((e, BLU, 0.15), (r, ORG, -0.15)):
        a.plot(np.nanpercentile(v, [16, 84]), [y + dy] * 2, color=c, lw=1.2, alpha=0.7); a.plot(np.nanmedian(v), y + dy, 'o', color=c, ms=2.8)
    a.text(1.02, y, f'{int(np.sum((e > r) & np.isfinite(e) & np.isfinite(r)))}/{int(np.sum(np.isfinite(e) & np.isfinite(r)))}', transform=a.get_yaxis_transform(), fontsize=5.5, va='center', color=INK2)
B = V.load('_v7_B', 'pressure')
if B:
    sb = sorted(B); xb = np.nanmean(V.arr(B, sb, 'HS1', 1)[:, U], 1); y = 0
    a.plot(np.nanpercentile(xb, [16, 84]), [y] * 2, color=GRY, lw=1.2); a.plot(np.nanmedian(xb), y, 'D', color=GRY, ms=2.8); order_lab = [short[t] for t in order] + ['rule B (pressure)']
else: order_lab = [short[t] for t in order]
a.axvspan(flo, fhi, color='0.9', lw=0, zorder=0); a.axvline(fm, color=BLK, lw=0.8, ls='--', zorder=0)
a.set_yticks(list(range(len(order), 0, -1)) + ([0] if B else [])); a.set_yticklabels(order_lab, fontsize=5.8); a.set_xlabel('mean Δlog D, usable links\n(median, 16–84 % of networks)')
a.plot([], [], 'o-', color=BLU, ms=2.8, label='catalogue clouds'); a.plot([], [], 'o-', color=ORG, ms=2.8, label='rotated clouds'); a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=6)
a.text(1.02, len(order) + 0.9, 'real>rot', transform=a.get_yaxis_transform(), fontsize=5.5, color=INK2)
# c: path through stimulations
a = ax[2]; xs = np.arange(len(V.ORDER) + 1)
for X, c, nm in ((E, BLU, 'catalogue'), (R, ORG, 'rotated')):
    P = np.array([[0] + [np.nanmean(V.arr(X, [sd], h, 1)[0, U]) for h in V.ORDER] for sd in s])
    a.fill_between(xs, *np.nanpercentile(P, [16, 84], 0), color=c, alpha=0.15, lw=0); a.plot(xs, np.nanmedian(P, 0), 'o-', color=c, ms=2.5, lw=1, label=nm)
a.axhline(fm, color=BLK, lw=0.8, ls='--'); a.set_xticks(xs); a.set_xticklabels(['pre'] + V.ORDER, fontsize=6, rotation=45); a.set_ylabel('mean Δlog D, usable links'); a.legend(fontsize=6, loc='upper left')
for a, t in zip(ax, 'abc'): a.text(-0.18 if t != 'b' else -0.42, 1.03, t, transform=a.transAxes, fontweight='bold', fontsize=9)
fig.savefig(f'{FIG}/v7_null.png', dpi=250, bbox_inches='tight'); fig.savefig(f'{FIG}/v7_null.pdf', bbox_inches='tight')
pd.DataFrame(rows, columns=['tag', 'real_med', 'rot_med', 'real_gt_rot', 'n']).to_csv('out/concept_campaign/v7_null_summary.csv', index=False)
# Fig B links
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.0), gridspec_kw=dict(wspace=0.35))
for a, A, c, nm in ((ax[0], AE, BLU, 'catalogue clouds'), (ax[1], AR, ORG, 'rotated clouds')):
    m, lo, hi = np.nanmedian(A, 0), np.nanpercentile(A, 16, 0), np.nanpercentile(A, 84, 0); ok = U & np.isfinite(m)
    a.plot([-1, 2], [-1, 2], color='0.85', lw=0.6); a.axhline(0, color='0.9', lw=0.5); a.axvline(0, color='0.9', lw=0.5)
    a.errorbar(fD[ok], m[ok], yerr=[m[ok] - lo[ok], hi[ok] - m[ok]], fmt='s', color=c, ms=3.5, elinewidth=0.6, capsize=1.2, mec='white', mew=0.3)
    r, p = spearmanr(fD[ok], m[ok]); a.text(0.04, 0.96, f'{nm}\nSpearman ρ = {r:+.2f} (p = {p:.2f}), n = {ok.sum()} links', transform=a.transAxes, va='top', fontsize=6.3)
    a.set_xlabel('field Δlog D (Theis, v1.3)'); a.set_ylabel('model Δlog D (median of networks)'); a.set_xlim(-0.6, 1.3); a.set_ylim(-0.6, 1.3)
fig.savefig(f'{FIG}/v7_links.png', dpi=250, bbox_inches='tight'); fig.savefig(f'{FIG}/v7_links.pdf', bbox_inches='tight')
print(f'field usable mean {fm:.2f} [{flo:.2f}, {fhi:.2f}]; main real {np.nanmedian(xe):.2f} rot {np.nanmedian(xr):.2f}, n={len(s)}'); print(pd.DataFrame(rows).round(2).to_string(index=False))
