"""FS8 figure (supplement; descriptive of the frozen fs8 results; null rho values recomputed with the frozen code and checked
against the frozen means).  a: Delta log T vs local cumulative moment (R = 3 m) with 2/3 and 1 reference slopes;
b: real rho vs the 48 rotated-cloud rho values (Delta T = pre-registered main response, and Delta log T);
c: rho across the sensitivity cases.   python fig_fs8_1.py -> figures_out/fs8_fig_1.{png,pdf}"""
import os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); OUTF = 'figures_out/fs8_fig_1'
assert not os.path.exists(OUTF + '.png') and not os.path.exists(OUTF + '.pdf')
import fs8_moment as F
J = json.load(open('figures_out/fs8_summary.json')); R = pd.read_csv('figures_out/fs8_summary_rows.csv', index_col=0)
null = {}
for resp in ('dT', 'dlogT'):
    rr = np.array([F.rho(F.table(F.sums(F.rotated(sd), 3.0)), resp)[0] for sd in F.ROT_SEEDS], float)
    assert abs(np.nanmean(rr) - J['main_R3'][resp]['null_rot']['mean']) < 1e-9, 'recompute != frozen'
    null[resp] = rr[np.isfinite(rr)]
GR, INK, C1, C2 = '#8a8a8a', '#333333', '#257de0', '#f47230'
plt.rcParams.update({'font.size': 7.5, 'axes.edgecolor': GR, 'axes.linewidth': 0.7, 'xtick.color': '#444', 'ytick.color': '#444'})
fig, ax = plt.subplots(1, 3, figsize=(7.4, 3.15)); a, b, c = ax
for A in ax: A.set_box_aspect(1)
# a
X0 = 2.0                                                    # x position of the 'no event within 3 m' strip
x = np.where(R.sumM0 > 0, np.log10(R.sumM0.clip(lower=1)), X0)
for inj, mk in ((True, 'o'), (False, 'o')):
    q = R.inj == inj
    a.errorbar(x[q], R.dlogT[q], yerr=2 * R.se[q], fmt='none', ecolor='#bbbbbb', elinewidth=0.7, zorder=1)
    a.scatter(x[q], R.dlogT[q], s=22, marker=mk, facecolor=INK if inj else 'white', edgecolor=INK, lw=0.8, zorder=3,
              label='injection interval' if inj else 'monitoring interval')
a.axvspan(X0 - 0.5, X0 + 0.5, color='#f0f0f0', lw=0, zorder=0); a.text(X0, -1.55, 'no event\n≤ 3 m', ha='center', va='bottom', fontsize=6, color='#666')
a.axhline(0, c=GR, lw=0.6)
pos = R[(R.sumM0 > 0) & (R.dlogT > 0)]; xc, yc = np.log10(pos.sumM0).mean(), np.log10(pos.dlogT).mean()
xs = np.linspace(3, 9, 50)
for s, ls, lb in ((2 / 3, '--', 'slope 2/3'), (1.0, ':', 'slope 1')):
    yy = 10 ** (yc + s * (xs - xc)); m = (yy > 0.02) & (yy < 3.0)
    a.plot(xs[m], yy[m], c=C1, ls=ls, lw=1.0, label=f'{lb} (Yu et al.; position arbitrary)')
for k, dx, dy in (('inj2p1', 0.15, 0.08), ('inj2p2', 0.15, 0.08), ('inj2p3', 0.15, -0.18), ('inj2p5', 0.15, 0.05), ('prp1p2', 0.15, 0.05)):
    a.text(x[R.index.get_loc(k)] + dx, R.dlogT[k] + dy, k.upper().replace('P', '.P'), fontsize=5.6, color='#555')
a.set_xlim(1.4, 9.0); a.set_ylim(-1.6, 2.8)
a.set_xticks([2, 3, 4, 5, 6, 7, 8, 9]); a.set_xticklabels(['', '3', '4', '5', '6', '7', '8', '9'])
a.set_xlabel(r'$\log_{10}\,\Sigma M_0$ within 3 m (N m)'); a.set_ylabel(r'$\Delta\log T$ (pulse tests)')
a.set_title('a  gain vs local seismic moment', loc='left', fontsize=8); a.legend(frameon=False, fontsize=5.6, loc='upper left')
# b
for i, (resp, lb) in enumerate((('dT', r'$\Delta T$ (main)'), ('dlogT', r'$\Delta\log T$'))):
    v = null[resp]; jit = np.random.default_rng(5).uniform(-0.12, 0.12, len(v))
    b.scatter(i + jit, v, s=7, c='#b0b0b0', lw=0, zorder=2)
    r0 = J['main_R3'][resp]['rho']; b.plot([i - 0.25, i + 0.25], [r0, r0], c=C2, lw=2, zorder=3)
    b.text(i + 0.28, r0, f"{r0:+.2f}\n{100 * J['main_R3'][resp]['null_rot']['frac_ge']:.0f}% of\nrotations ≥", fontsize=5.6, va='center', color=C2)
b.axhline(0, c=GR, lw=0.6); b.set_xticks([0, 1]); b.set_xticklabels([r'$\Delta T$ (main)', r'$\Delta\log T$']); b.set_xlim(-0.5, 1.9)
b.set_ylim(-1, 1); b.set_ylabel(r'Spearman $\rho$ with $\Sigma M_0$ (R = 3 m)')
b.set_title('b  real catalogue vs rotated clouds', loc='left', fontsize=8)
# c
cases = [('R = 1.5 m', J['sens']['R1.5']), ('R = 3 m (main)', J['main_R3']), ('R = 5 m', J['sens']['R5.0']), ('events ≥ M$_c$', J['sens']['Mc_only_R3']),
         ('OLS calibration', J['sens']['cal_OLS_R3']), ('RMA calibration', J['sens']['cal_RMA_R3']), ('injection (n = 6)', J['groups']['injection']),
         ('monitoring (n = 6)', J['groups']['monitoring'])]
for j, (lb, o) in enumerate(cases):
    y = len(cases) - 1 - j
    c.scatter(o['dT']['rho'], y + 0.12, s=18, c=C2, zorder=3, label=r'$\Delta T$' if j == 0 else None)
    c.scatter(o['dlogT']['rho'], y - 0.12, s=18, facecolor='white', edgecolor=C1, lw=1, zorder=3, label=r'$\Delta\log T$' if j == 0 else None)
c.axvline(0, c=GR, lw=0.6); c.set_yticks(range(len(cases))); c.set_yticklabels([l for l, _ in cases][::-1], fontsize=6.3)
c.set_xlim(-1, 1); c.set_xlabel(r'Spearman $\rho$'); c.set_title('c  robustness (none p < 0.05)', loc='left', fontsize=8)
c.legend(frameon=False, fontsize=6, loc='lower right')
fig.text(0.01, 0.01, 'a: one point per packer interval; bars ±2σ repeat noise; ΣM₀ from Villiger et al. v09 HS events within 3 m of the interval '
         '(Mw = MA + 1.35). Δlog T is shown (not the pre-registered ΔT) so that decreases are visible.\n'
         'b: 48 rotated-cloud nulls (site_v7 rotations). Tests and choices: Docs log entry of 10 Dec 2026, code fs8_moment.py.',
         fontsize=5.8, va='bottom')
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(OUTF + '.png', dpi=250); fig.savefig(OUTF + '.pdf'); print('written', OUTF)
