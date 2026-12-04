"""Summary + figure for tc_three_models_v9.py (pre-registered 4 Dec 2026 11:30)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
OUT = 'out/concept_campaign'; FD = pd.read_csv(f'{OUT}/tc_three_models_field.csv'); MD = pd.read_csv(f'{OUT}/tc_three_models_v9.csv')
M = [('theis', 'Theis (n = 2)'), ('cj', 'Cooper–Jacob'), ('grf', 'Barker GRF (n free)')]
# field: pre/post side by side
fw = FD.pivot_table(index=['source', 'obs', 'r'], columns='camp', values=['logD_theis', 'logD_grf', 'logD_cj', 'n_grf', 't0_cj'])
fw.columns = [f'{a}_{b}' for a, b in fw.columns]; fw = fw.reset_index()
# v9: same set as the D/D0 figure = Theis A/B pre and post
import glob, re, pickle
keep = []
for f in glob.glob(f'{OUT}/site_v9_test_parts/patch_[0-9]*.pkl'):   # the archived D/D0-figure set (pipeline fits passing pre and post)
    s_ = int(re.findall(r'_(\d+)\.pkl', f)[0]); R = pickle.load(open(f, 'rb'))
    for k, a in R['links0'].items():
        b = R['snaps']['HS1']['links'][k]
        if a[0] and b[0] and np.isfinite(a[1]) and np.isfinite(b[1]) and a[1] > 0 and b[1] > 0: keep.append((s_, k[0], k[1]))
ms = MD.merge(pd.DataFrame(keep, columns=['seed', 'source', 'obs']), on=['seed', 'source', 'obs'])
lines = [f'field: {len(fw)} usable pairs; v9: {len(ms)} realisation x pair values (the D/D0-figure set: pipeline Theis fits passing pre and post); all three methods refitted on the field-window curves']
res = {}
for key, nm in M:
    for lab, d in (('field', fw), ('v9', ms)):
        x0, x1 = d[f'logD_{key}_pre'], d[f'logD_{key}_post']; ok = np.isfinite(x0) & np.isfinite(x1); r = x1[ok] - x0[ok]
        lr = stats.linregress(x0[ok], r); rho = stats.spearmanr(x0[ok], r)[0]
        res[(key, lab)] = (x0[ok].values, r.values)
        lines.append(f'{nm:20s} {lab:5s}: n {ok.sum():3d}; median log(D/D0) = log(tc_pre/tc_post) {np.median(r):+.2f}; '
                     f'median log tc_pre {np.median(np.log10(d.r[ok] ** 2 / 4) - x0[ok]):.2f} s; slope vs log D0 {lr.slope:+.2f}; Spearman {rho:+.2f}')
for lab, d in (('field', fw), ('v9', ms)):
    for camp in ('pre', 'post'):
        a, b, c = d[f'logD_theis_{camp}'], d[f'logD_cj_{camp}'], d[f'logD_grf_{camp}']; k = np.isfinite(a) & np.isfinite(b) & np.isfinite(c)
        lines.append(f'agreement {lab} {camp}: CJ - Theis median {np.median(b[k] - a[k]):+.2f} log (rho {stats.spearmanr(a[k], b[k])[0]:.2f}); '
                     f'GRF - Theis {np.median(c[k] - a[k]):+.2f} (rho {stats.spearmanr(a[k], c[k])[0]:.2f}); n_grf median {np.median(d[f"n_grf_{camp}"].dropna()):.2f}')
open(f'{OUT}/tc_three_models_summary.txt', 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
fig, ax = plt.subplots(1, 3, figsize=(7.48, 2.8), constrained_layout=True, sharey=True, sharex=True)
for a, (key, nm) in zip(ax, M):
    for lab, c, mk, s in (('v9', '#257de0', 'o', 6), ('field', '#222222', 's', 16)):
        x, y = res[(key, lab)]; a.scatter(x, y, s=s, c=c if lab == 'field' else c, alpha=0.9 if lab == 'field' else 0.35, marker=mk, edgecolor='white', lw=.3, label=f'{lab} (n {len(x)})', zorder=3 if lab == 'field' else 2)
        lr = stats.linregress(x, y); xx = np.linspace(-3, 0.5, 10); a.plot(xx, lr.intercept + lr.slope * xx, c=c, lw=1.1, ls='-' if lab == 'field' else '--')
        a.text(0.97, 0.95 if lab == 'field' else 0.86, f'{lab}: slope {lr.slope:+.2f}, median {np.median(y):+.2f}', transform=a.transAxes, ha='right', va='top', fontsize=6, color=c)
    a.axhline(0, c='0.5', lw=.6); a.set_title(nm, fontsize=7.5, loc='left'); a.set_xlabel('pre-stimulation log D₀ (m²/s)')
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
    a.grid(True, lw=0.4, color='#e6e6e6'); a.set_axisbelow(True)
ax[0].set_ylabel('log(D/D₀) = log(t_c,pre / t_c,post)'); ax[0].legend(fontsize=6, loc='lower left', frameon=False)
for a_, l_ in zip(ax, 'abc'): a_.annotate(l_ + '.', xy=(0, 1), xycoords='axes fraction', xytext=(-24, 6), textcoords='offset points', fontweight='bold', fontsize=9)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/tc_three_models.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
