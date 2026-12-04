"""t_c = r^2/4D vs source-monitoring distance r, pre and post stimulation, for Theis, Cooper-Jacob and Barker GRF; field (23 usable pairs)
and v9 (the 127-value D/D0-figure set, refitted on field windows; from tc_three_models_*.csv). Power-law fits t_c = a r^m by OLS in log-log
(m = 2 means D independent of distance). Log-log axes."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import glob, re, pickle, numpy as np, pandas as pd, matplotlib, matplotlib.ticker; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
OUT = 'out/concept_campaign'; GREY, BLUE, INK2 = '#8c8c8c', '#257de0', '#6b6b6b'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2})
FD = pd.read_csv(f'{OUT}/tc_three_models_field.csv'); MD = pd.read_csv(f'{OUT}/tc_three_models_v9.csv')
keep = []
for f in glob.glob(f'{OUT}/site_v9_test_parts/patch_[0-9]*.pkl'):
    s = int(re.findall(r'_(\d+)\.pkl', f)[0]); R = pickle.load(open(f, 'rb'))
    for k, a in R['links0'].items():
        b = R['snaps']['HS1']['links'][k]
        if a[0] and b[0] and np.isfinite(a[1]) and np.isfinite(b[1]) and a[1] > 0 and b[1] > 0: keep.append((s, k[0], k[1]))
MS = MD.merge(pd.DataFrame(keep, columns=['seed', 'source', 'obs']), on=['seed', 'source', 'obs'])
M = [('theis', 'Theis (n = 2)'), ('cj', 'Cooper–Jacob'), ('grf', 'Barker GRF (n free)')]
fig, ax = plt.subplots(1, 3, figsize=(7.48, 3.0), constrained_layout=True, sharey=True); lines = []
for a, (key, nm) in zip(ax, M):
    ty = 0.97
    for camp, c in (('pre', GREY), ('post', BLUE)):
        fv = FD[FD.camp == camp]; fr, ft = fv.r.values, np.log10(fv.r.values ** 2 / 4) - fv[f'logD_{key}'].values
        mr, mt = MS.r.values, np.log10(MS.r.values ** 2 / 4) - MS[f'logD_{key}_{camp}'].values
        a.scatter(np.log10(mr), mt, s=6, c=c, alpha=0.3, lw=0, zorder=2)
        a.scatter(np.log10(fr), ft, s=22, c=c, marker='s', edgecolor='k', lw=0.5, zorder=4)
        rr = np.logspace(np.log10(3), np.log10(30), 10)
        for lab, x, y, ls in (('field', fr, ft, '-'), ('v9', mr, mt, '--')):
            ok = np.isfinite(y); lr = stats.linregress(np.log10(x[ok]), y[ok]); a.plot(np.log10(rr), lr.intercept + lr.slope * np.log10(rr), c=c, lw=1.1, ls=ls)
            a.text(0.03, ty, f'{lab} {camp}: m = {lr.slope:.1f}', transform=a.transAxes, fontsize=6, color=c, va='top'); ty -= 0.075
            lines.append(f'{nm:20s} {lab:5s} {camp:4s}: t_c ∝ r^{lr.slope:.2f} (95% ±{1.96 * lr.stderr:.2f}), n {ok.sum()}, median t_c {10 ** np.median(y[ok]):.0f} s')
    lx = np.linspace(np.log10(3), np.log10(30), 20)
    for lD in (-2, -1, 0, 1):   # normal (n = 2) diffusion: t_c = r^2 / 4D
        ly = 2 * lx - np.log10(4) - lD; a.plot(lx, ly, c='#c8a24a', lw=0.7, ls=':', zorder=1)
        j = np.searchsorted(ly, 4.75) - 1 if ly[-1] > 4.75 else len(lx) - 1
        a.text(lx[j], ly[j], f'D = 10$^{{{lD}}}$', fontsize=5.5, color='#a8822a', ha='right' if j < len(lx) - 1 else 'left', va='bottom', rotation=0)
    a.set_xlim(np.log10(3), np.log10(30)); a.set_ylim(0, 5)
    a.set_title(nm, fontsize=7.5, loc='left'); a.set_xlabel('log r (m)')
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
    a.grid(True, lw=0.4, color='#e6e6e6', which='major'); a.set_axisbelow(True)
ax[0].set_ylabel('log t_c (s),  t_c = r²/4D')
for a_, l_ in zip(ax, 'abc'): a_.annotate(l_ + '.', xy=(0, 1), xycoords='axes fraction', xytext=(-24, 6), textcoords='offset points', fontweight='bold', fontsize=9)
h = [plt.Line2D([], [], c=GREY, lw=0, marker='s', mec='k', mew=.5, ms=5), plt.Line2D([], [], c=BLUE, lw=0, marker='s', mec='k', mew=.5, ms=5),
     plt.Line2D([], [], c=GREY, lw=0, marker='o', ms=3, alpha=.5), plt.Line2D([], [], c=BLUE, lw=0, marker='o', ms=3, alpha=.5),
     plt.Line2D([], [], c='k', lw=1.1), plt.Line2D([], [], c='k', lw=1.1, ls='--'), plt.Line2D([], [], c='#c8a24a', lw=0.8, ls=':')]
fig.legend(h, ['field pre', 'field post', 'v9 pre', 'v9 post', 'fit field', 'fit v9', 'normal diffusion, D in m²/s'], loc='outside lower center', ncol=7, fontsize=6.5, frameon=False)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/tc_vs_r.{e}', dpi=300, bbox_inches='tight', pad_inches=0.03)
open(f'{OUT}/tc_vs_r.txt', 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
