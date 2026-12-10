"""FS8 figure (supplement; descriptive of the frozen fs8 results; null rho values recomputed with the frozen code and checked
against the frozen means).  a: Delta log T vs local cumulative moment (R = 3 m) with 2/3 and 1 reference slopes;
b: real rho vs the 48 rotated-cloud rho values (Delta T = pre-registered main response, and Delta log T);
c: rho across the sensitivity cases.   python fig_fs8_4.py -> figures_out/fs8_fig_4 (v4: footer wrapped; v3: annotation/legend/footer overlaps fixed; v2: panel a on the pre-registered response log10 dT, so the reference slopes are meaningful; labels, legends and footer fixed).{png,pdf}"""
import os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); OUTF = 'figures_out/fs8_fig_4'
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
# a  (pre-registered response: log10 Delta T for gains; decreases in a strip below; marker shape = group; filled = gain beyond 2 sigma)
lab = lambda k: k[:-2].upper() + '.' + k[-2:].upper()
X0 = 2.0; x = np.where(R.sumM0 > 0, np.log10(R.sumM0.clip(lower=1)), X0)
YD = -9.6                                                   # y position of the decrease strip
y = np.where(R.dT > 0, np.log10(R.dT.clip(lower=1e-30)), YD)
sig = (R.dlogT > 2 * R.se).values
for inj, mk in ((True, 'o'), (False, 's')):
    for sg in (True, False):
        q = ((R.inj == inj).values) & (sig == sg)
        a.scatter(x[q], y[q], s=24, marker=mk, facecolor=INK if sg else 'white', edgecolor=INK, lw=0.8, zorder=3)
a.axvspan(X0 - 0.5, X0 + 0.5, color='#f0f0f0', lw=0, zorder=0); a.axhspan(YD - 0.45, YD + 0.45, color='#f0f0f0', lw=0, zorder=0)
a.text(X0, -4.25, 'no event', ha='center', va='top', fontsize=5.6, color='#666'); a.text(8.95, YD + 0.5, 'decrease', ha='right', va='bottom', fontsize=5.6, color='#666')
pos = R[(R.sumM0 > 0) & (R.dT > 0)]; xc, yc = np.log10(pos.sumM0).mean(), np.log10(pos.dT).mean(); xs = np.linspace(3, 9, 50)
for s_, ls in ((2 / 3, '--'), (1.0, ':')):
    yy = yc + s_ * (xs - xc); m = (yy > -9.0) & (yy < -4.2); a.plot(xs[m], yy[m], c=C1, ls=ls, lw=1.0)
for k, dx, dy in (('inj2p1', 0.18, 0.0), ('inj2p2', 0.18, 0.0), ('inj2p3', 0.05, 0.42), ('inj2p5', -0.2, 0.0), ('prp1p2', 0.2, -0.3), ('prp1p1', 0.0, 0.3)):
    ii = R.index.get_loc(k); a.text(x[ii] + dx, y[ii] + dy, lab(k), fontsize=5.4, color='#555', ha='right' if dx < 0 else ('center' if dx == 0 else 'left'), va='center')
a.set_xlim(1.4, 9.0); a.set_ylim(-10.1, -4.2)
a.set_xticks([2, 3, 4, 5, 6, 7, 8, 9]); a.set_xticklabels(['', '3', '4', '5', '6', '7', '8', '9'])
a.set_yticks([-9, -8, -7, -6, -5]); a.set_xlabel(r'$\log_{10}\,\Sigma M_0$ within 3 m (N m)'); a.set_ylabel(r'$\log_{10}\,\Delta T$ (m$^2$ s$^{-1}$)')
a.set_title('a  gain vs local seismic moment', loc='left', fontsize=8)
H = [plt.Line2D([], [], ls='', marker='o', mfc=INK, mec=INK, ms=4.5), plt.Line2D([], [], ls='', marker='s', mfc=INK, mec=INK, ms=4.5),
     plt.Line2D([], [], ls='', marker='o', mfc='white', mec=INK, ms=4.5), plt.Line2D([], [], c=C1, ls='--', lw=1), plt.Line2D([], [], c=C1, ls=':', lw=1)]
fig.legend(H, ['injection interval', 'monitoring interval', 'open: no gain beyond 2σ noise', 'slope 2/3 (Yu et al.)', 'slope 1'],
           loc='lower left', bbox_to_anchor=(0.04, 0.12), ncol=5, frameon=False, fontsize=6)
# b
for i, (resp, lb) in enumerate((('dT', r'$\Delta T$ (main)'), ('dlogT', r'$\Delta\log T$'))):
    v = null[resp]; jit = np.random.default_rng(5).uniform(-0.12, 0.12, len(v))
    b.scatter(i + jit, v, s=7, c='#b0b0b0', lw=0, zorder=2)
    r0 = J['main_R3'][resp]['rho']; b.plot([i - 0.25, i + 0.25], [r0, r0], c=C2, lw=2, zorder=3)
    b.text(i, -0.9, f"real ρ {r0:+.2f}\n{100 * J['main_R3'][resp]['null_rot']['frac_ge']:.0f}% of rotations\nreach it", fontsize=5.6, ha='center', va='bottom', color=C2)
b.axhline(0, c=GR, lw=0.6); b.set_xticks([0, 1]); b.set_xticklabels([r'$\Delta T$ (main)', r'$\Delta\log T$']); b.set_xlim(-0.6, 1.6)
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
c.set_xlim(-1, 1); c.set_ylim(-0.6, 8.6); c.set_xlabel(r'Spearman $\rho$'); c.set_title('c  robustness (none p < 0.05)', loc='left', fontsize=8)
c.legend(frameon=False, fontsize=6, loc='upper left', bbox_to_anchor=(0.0, 1.0), handletextpad=0.2, borderaxespad=0.2)
fig.text(0.01, 0.01, "a: one point per packer interval (pulse-test T before/after); ΣM₀ from Villiger et al. v09 HS events within 3 m (Mw = MA + 1.35).\n"
         "Reference slopes pass through the data centroid (only the slope matters). b: grey = 48 rotated-cloud nulls (site_v7 rotations).\n"
         "c: filled ΔT, open Δlog T. Tests and choices: Docs log, 10 Dec 2026; code fs8_moment.py.", fontsize=5.8, va='bottom')
fig.tight_layout(rect=(0, 0.16, 1, 1)); fig.savefig(OUTF + '.png', dpi=250); fig.savefig(OUTF + '.pdf'); print('written', OUTF)
