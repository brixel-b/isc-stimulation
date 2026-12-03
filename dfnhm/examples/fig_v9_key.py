"""PROTOCOL v9 key figures (M14 network, held-out seeds 27-50; sensitivities 27-42). Field: link table v12, 23 usable links (Theis, v1.3); field band = 95 % bootstrap CI of the mean.
v9_null: (a) v8a vs C1 per network; (b) all v8 ensembles with v7 references; (c) path through the six stimulations.
v9_split: bulk targets dlogD, dlogT, dlogS (usable-link means; median and 16-84 % over networks) for field, v7 and v8 variants.
v9_links: per-interval-pair model (ensemble median) vs field for v7 main, v8a and v9 (pairs fitted in >= 5 realisations; coverage decision 3 Dec 22:05)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import glob, re, pickle, warnings, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
warnings.filterwarnings('ignore'); import analyse_v7 as V
BLK, BLU, ORG, GRY, INK2, GRN = '#1a1a1a', '#257de0', '#f47230', '0.6', '#6b6b6b', '#2f9e5b'
plt.rcParams.update({'font.size': 7.5, 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False})
U, fD = V.U, V.fD; FIG = str(_ROOT / 'figures_out'); P = pd.read_csv(str(_ROOT / 'data') + '/cri_paired_D_v12.csv'); u = P.usable.values.astype(bool)
fT, fS = np.log10(P.T1 / P.T0).values, np.log10(P.S1 / P.S0).values
rng = np.random.default_rng(0); boot = lambda v: np.percentile([np.mean(rng.choice(v, len(v))) for _ in range(4000)], [2.5, 97.5])
fm = fD[U].mean(); flo, fhi = boot(fD[U])
import os
TV, TC = os.environ.get('V9TAG', '_v9_test'), os.environ.get('V9C1TAG', '_v9_testC1')
def load(tag, mode):
    tag = {'_v9_test': TV, '_v9_testC1': TC}.get(tag, tag)
    return _load(tag, mode)
def _load(tag, mode): return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'out/concept_campaign/site{tag}_parts/{mode}_[0-9]*.pkl')}
ENS = [('_v7_main', 'events', 'v7: catalogue clouds (ref.)'), ('_v8a', 'patch', 'v8a: patches, v7 network model (ref.)'), ('_v9_test', 'patch', 'v9: held-out, λ = 5 m'), ('_v9_testC1', 'patch_mis', 'v9 control: other fault zone'),
       ('_v9s_noND_test', 'patch', 'v9 trend without ND, λ = 6 m'), ('_v9s_noND_testC1', 'patch_mis', '  control'), ('_v9s_sig10_test', 'patch', 'v9 σ = 1.0, λ = 6 m'), ('_v9s_sig10_testC1', 'patch_mis', '  control'),
       ('_v9s_sig25_test', 'patch', 'v9 σ = 2.5, λ = 6 m'), ('_v9s_sig25_testC1', 'patch_mis', '  control')]
def col(t): return GRY if t == '_v7_main' else INK2 if t == '_v8a' else ORG if 'C1' in t else BLU if t == '_v9_test' else GRN
R = {(t, m): load(t, m) for t, m, _ in ENS}
def stat(t, m, i=1, h='HS1'):
    X = R[(t, m)]; s = sorted(X); A = V.arr(X, s, h, i); return s, A, np.nanmean(A[:, U], 1)
fig, ax = plt.subplots(1, 3, figsize=(8.6, 3.2), gridspec_kw=dict(width_ratios=[1, 1.45, 1], wspace=0.95))
s8, A8, x8 = stat('_v9_test', 'patch'); s1, A1, x1 = stat('_v9_testC1', 'patch_mis'); d8, d1 = dict(zip(s8, x8)), dict(zip(s1, x1)); ss = sorted(set(s8) & set(s1))
a = ax[0]; xa, xb = np.array([d1[k] for k in ss]), np.array([d8[k] for k in ss]); lim = (-0.15, 0.65)
a.axhspan(flo, fhi, color='0.9', lw=0); a.axhline(fm, color=BLK, lw=0.8, ls='--'); a.plot(lim, lim, color='0.8', lw=0.6); a.scatter(xa, xb, s=9, color=BLU, edgecolor='white', lw=0.3)
ok = np.isfinite(xa) & np.isfinite(xb); a.text(0.96, 0.04, f'{int(np.sum(xb[ok] > xa[ok]))}/{ok.sum()} realisations above 1:1\n(T4 threshold 90 %)', transform=a.transAxes, va='bottom', ha='right', fontsize=6.3)
a.text(lim[1] - 0.02, fm + 0.01, 'field mean ± 95 % CI', ha='right', va='bottom', fontsize=6); a.set_xlim(lim); a.set_ylim(lim)
a.set_xlabel('control (other fault zone):\nmean Δlog D per realisation'); a.set_ylabel('targeted zones: mean Δlog D per realisation')
a = ax[1]; n = len(ENS)
for i, (t, m, nm) in enumerate(ENS):
    _, _, x = stat(t, m); y = n - i; c = col(t)
    a.plot(np.nanpercentile(x, [16, 84]), [y, y], color=c, lw=1.3); a.plot(np.nanmedian(x), y, 'o', color=c, ms=3.2)
    a.text(1.02, y, f'n={np.isfinite(x).sum()}', transform=a.get_yaxis_transform(), fontsize=5.5, va='center', color=INK2)
a.axvspan(flo, fhi, color='0.9', lw=0, zorder=0); a.axvline(fm, color=BLK, lw=0.8, ls='--', zorder=0)
a.set_yticks(range(n, 0, -1)); a.set_yticklabels([e[2] for e in ENS], fontsize=6); a.set_xlabel('mean Δlog D, usable interval pairs\n(median, 16–84 % of realisations)')
a = ax[2]; xs = np.arange(len(V.ORDER) + 1)
for (t, m), c, nm in ((('_v7_main', 'events'), GRY, 'v7 catalogue'), (('_v8a', 'patch'), INK2, 'v8a'), (('_v9_test', 'patch'), BLU, 'v9'), (('_v9_testC1', 'patch_mis'), ORG, 'v9 control')):
    X = R[(t, m)]; s = sorted(X); Pp = np.array([[0] + [np.nanmean(V.arr(X, [sd], h, 1)[0, U]) for h in V.ORDER] for sd in s])
    a.fill_between(xs, *np.nanpercentile(Pp, [16, 84], 0), color=c, alpha=0.13, lw=0); a.plot(xs, np.nanmedian(Pp, 0), 'o-', color=c, ms=2.5, lw=1, label=nm)
a.axhline(fm, color=BLK, lw=0.8, ls='--'); a.set_xticks(xs); a.set_xticklabels(['pre'] + V.ORDER, fontsize=6, rotation=45); a.set_ylabel('mean Δlog D, usable interval pairs'); a.legend(fontsize=6, loc='upper left')
for a, t in zip(ax, 'abc'): a.text(-0.18 if t != 'b' else -0.62, 1.03, t, transform=a.transAxes, fontweight='bold', fontsize=9)
fig.savefig(f'{FIG}/v9_null.png', dpi=250, bbox_inches='tight'); fig.savefig(f'{FIG}/v9_null.pdf', bbox_inches='tight')
# split
SEL = [('_v7_main', 'events', 'v7'), ('_v8a', 'patch', 'v8a'), ('_v9_test', 'patch', 'v9'), ('_v9s_noND_test', 'patch', 'no ND'), ('_v9s_sig10_test', 'patch', 'σ 1.0'), ('_v9s_sig25_test', 'patch', 'σ 2.5'), ('_v9_testC1', 'patch_mis', 'v9 control')]
fig, ax = plt.subplots(1, 4, figsize=(9.4, 2.6), gridspec_kw=dict(wspace=0.5))
for a, (i, nm, fv) in zip(ax, ((1, 'Δlog D', fD), (3, 'Δlog T', fT), (2, 'Δlog S', fS))):
    fv = fv[u]; lo, hi = boot(fv); a.axhspan(lo, hi, color='0.9', lw=0); a.axhline(fv.mean(), color=BLK, ls='--', lw=0.8); a.axhline(0, color='0.85', lw=0.5)
    for j, (t, m, lab) in enumerate(SEL):
        _, _, x = stat(t, m, i); c = col(t)
        a.plot([j, j], np.nanpercentile(x, [16, 84]), color=c, lw=1.3); a.plot(j, np.nanmedian(x), 'o', color=c, ms=3.5)
    a.set_xticks(range(len(SEL))); a.set_xticklabels([e[2] for e in SEL], rotation=45, fontsize=6.3); a.set_title(nm, fontsize=8); a.set_xlim(-0.6, len(SEL) - 0.4)
ax[0].set_ylabel('mean over usable interval pairs\n(field: dashed ± 95 % CI)')
a = ax[3]; a.axhspan(0.43, 0.84, color='0.9', lw=0); a.axhline(15 / 23, color=BLK, ls='--', lw=0.8)
for j, (t, m, lab) in enumerate(SEL):
    f = {'_v9_test': 'v9', '_v9s_noND_test': 'v9s_noND', '_v9s_sig10_test': 'v9s_sig10', '_v9s_sig25_test': 'v9s_sig25'}.get(t)
    if f is None: continue
    d = pd.read_csv(f'out/concept_campaign/{f}_heldout_dn.csv').dn_med.dropna(); a.plot(j, np.mean(d > 0), 'o', color=col(t), ms=3.5); a.text(j, np.mean(d > 0) - 0.07, f'{len(d)}', ha='center', fontsize=5.5, color=INK2)
a.set_xticks(range(len(SEL))); a.set_xticklabels([e[2] for e in SEL], rotation=45, fontsize=6.3); a.set_title('interval pairs with rising n', fontsize=8); a.set_xlim(-0.6, len(SEL) - 0.4); a.set_ylim(0, 1)
a.text(0.02, 0.02, 'number = interval pairs with ≥ 5 fitted realisations', transform=a.transAxes, fontsize=5.3, color=INK2)
fig.savefig(f'{FIG}/v9_split.png', dpi=250, bbox_inches='tight'); fig.savefig(f'{FIG}/v9_split.pdf', bbox_inches='tight')
# links
fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.9), gridspec_kw=dict(wspace=0.35))
for a, (t, m, nm), c in zip(ax, (('_v7_main', 'events', 'v7 catalogue clouds'), ('_v8a', 'patch', 'v8a patches, v7 network model'), ('_v9_test', 'patch', 'v9 held-out (λ = 5 m)')), (GRY, INK2, BLU)):
    _, A, _ = stat(t, m); med, lo, hi = np.nanmedian(A, 0), np.nanpercentile(A, 16, 0), np.nanpercentile(A, 84, 0); ok = U & np.isfinite(med)
    a.plot([-1, 2], [-1, 2], color='0.85', lw=0.6); a.axhline(0, color='0.9', lw=0.5); a.axvline(0, color='0.9', lw=0.5)
    cov = np.sum(np.isfinite(A), 0); g5 = ok & (cov >= 5); lo5 = ok & (cov < 5)
    a.errorbar(fD[g5], med[g5], yerr=[med[g5] - lo[g5], hi[g5] - med[g5]], fmt='s', color=c, ms=3.5, elinewidth=0.6, capsize=1.2, mec='white', mew=0.3)
    a.plot(fD[lo5], med[lo5], 's', ms=3.5, mfc='white', mec=c, mew=0.7)
    r, p = spearmanr(fD[g5], med[g5]); rms = np.sqrt(np.mean((med[g5] - fD[g5]) ** 2))
    a.text(0.04, 0.96, f'{nm}\nρ = {r:+.2f} (p = {p:.2f}), RMS {rms:.2f}\n{g5.sum()} interval pairs fitted in ≥ 5 realisations' + (f'\n(open: {lo5.sum()} pair{"s" if lo5.sum() > 1 else ""} in 1–4, not used)' if lo5.sum() else ''), transform=a.transAxes, va='top', fontsize=6, bbox=dict(fc='white', ec='none', alpha=0.85, pad=1))
    a.set_xlabel('field Δlog D (Theis, v1.3)'); a.set_xlim(-0.6, 1.3); a.set_ylim(-0.6, 1.3)
ax[0].set_ylabel('model Δlog D (median of realisations)')
fig.savefig(f'{FIG}/v9_links.png', dpi=250, bbox_inches='tight'); fig.savefig(f'{FIG}/v9_links.pdf', bbox_inches='tight'); print('done')
