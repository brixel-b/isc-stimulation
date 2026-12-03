"""v9 figure: log(D/D0) vs D0 for the cross-hole links, field (Theis v1.3, usable links) vs synthetic cross-hole tests (same v1.3 Theis fit),
pre-stimulation vs final post-stimulation state (after HS1). Held-out networks 27-50; (a) v9 real zones, (b) C1 misplaced zone."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import glob, re, pickle, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import analyse_v7 as V
BLK, BLU, ORG, INK2 = '#1a1a1a', '#257de0', '#f47230', '#6b6b6b'
plt.rcParams.update({'font.size': 7.5, 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False})
K, U = V.K, V.U; F = V.F; fD0 = np.log10(F.D0.values); fr = np.log10(F.D1.values / F.D0.values)
def load(tag, mode): return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'out/concept_campaign/site{tag}_parts/{mode}_[0-9]*.pkl')}
def pairs(R):
    X0 = np.full((len(R), len(K)), np.nan); X1 = X0.copy()
    for a, s in enumerate(sorted(R)):
        L0, L1 = R[s]['links0'], R[s]['snaps']['HS1']['links']
        for j, k in enumerate(K):
            if L0[k][0] and L1[k][0] and L0[k][1] > 0 and L1[k][1] > 0: X0[a, j], X1[a, j] = np.log10(L0[k][1]), np.log10(L1[k][1] / L0[k][1])
    return X0, X1
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), sharey=True, gridspec_kw=dict(wspace=0.12))
ok = U & np.isfinite(fr); fb = np.polyfit(fD0[ok], fr[ok], 1)
for a, (tag, mode, nm, c) in zip(ax, ((__import__('os').environ.get('V9TAG', '_v9_test'), 'patch', 'targeted zones', BLU), (__import__('os').environ.get('V9C1TAG', '_v9_testC1'), 'patch_mis', 'control: other fault zone', ORG))):
    X0, X1 = pairs(load(tag, mode)); m = np.isfinite(X0) & U[None, :]
    a.scatter(X0[m], X1[m], s=3, color=c, alpha=0.18, lw=0, label='synthetic, each realisation × interval pair')
    md0, md1 = np.nanmedian(np.where(m, X0, np.nan), 0), np.nanmedian(np.where(m, X1, np.nan), 0); n = np.sum(m, 0); q = U & (n >= 5)
    a.scatter(md0[q], md1[q], s=22, marker='s', color=c, edgecolor='white', lw=0.4, label='synthetic, median per interval pair (≥ 5 realisations)')
    a.scatter(fD0[ok], fr[ok], s=24, facecolor='white', edgecolor=BLK, lw=0.8, label='field (Theis v1.3)', zorder=4)
    xs = np.linspace(-2.5, 1.5, 10); a.plot(xs, np.polyval(fb, xs), color=BLK, lw=0.8, ls='--')
    mb = np.polyfit(X0[m], X1[m], 1); a.plot(xs, np.polyval(mb, xs), color=c, lw=1.0)
    rf, rm = spearmanr(fD0[ok], fr[ok])[0], spearmanr(X0[m], X1[m])[0]
    a.text(0.03, 0.03, f'{nm}\nfield slope {fb[0]:+.2f} (ρ {rf:+.2f}, {ok.sum()} interval pairs)\nsynthetic slope {mb[0]:+.2f} (ρ {rm:+.2f}, {m.sum()} realisation × pair values)', transform=a.transAxes, fontsize=6, va='bottom')
    a.axhline(0, color='0.85', lw=0.5); a.set_xlabel('log D₀ (m²/s), pre-stimulation'); a.set_xlim(-2.6, 1.6)
ax[0].set_ylabel('log (D / D₀), after HS1'); ax[0].legend(fontsize=5.8, loc='upper right')
for a, t in zip(ax, 'ab'): a.text(-0.1, 1.03, t, transform=a.transAxes, fontweight='bold', fontsize=9)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/v9_dD_vs_D0.{e}', dpi=250, bbox_inches='tight')
print('field', fb, 'ok', ok.sum())
