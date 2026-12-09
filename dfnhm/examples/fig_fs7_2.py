"""FS7 figure: change vs distance to the nearest stimulated interval, single-hole (a) and cross-hole (b), with the pressure reach
during stimulation (largest responding distance per HS; range shaded, median dashed). Descriptive of frozen fs7 results.
python fig_fs7_2.py -> figures_out/fs7_fig_2 (v2: footer wrapped).{png,pdf}"""
import os, json, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); OUTF = 'figures_out/fs7_fig_2'
assert not os.path.exists(OUTF + '.png')
R = pd.read_csv('figures_out/fs7_summary_rows.csv'); J = json.load(open('figures_out/fs7_summary.json'))
pr = list(J['pressure_reach_during_stim']['per_hs'].values()); GR = '#8a8a8a'; C1, C2 = '#257de0', '#f47230'
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': GR, 'axes.linewidth': 0.7})
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.9))
for A, sc, yl, tt in ((ax[0], 'single', r'single-hole $\Delta\log k$', 'a  single-hole (non-stimulated intervals)'),
                      (ax[1], 'cross', r'cross-hole $\Delta\log D$', 'b  cross-hole (usable pairs)')):
    q = R[R.scale == sc]; A.set_box_aspect(1)
    A.axvspan(min(pr), max(pr), color='#eeeeee', lw=0); A.axvline(J['pressure_reach_during_stim']['median'], c='#444', ls='--', lw=0.8)
    A.axhline(0, c=GR, lw=0.6)
    for s, mk in ((True, 'o'), (False, 'o')):
        g = q[q.sig == s]; col = [C1 if v > 0 else C2 for v in g.delta]
        A.scatter(g.d, g.delta, s=22, marker=mk, facecolors=col if s else 'none', edgecolors=col, lw=0.9)
    A.set_xlim(-1, 26); A.set_xlabel('distance to nearest stimulated interval (m)'); A.set_ylabel(yl); A.set_title(tt, loc='left', fontsize=8)
    r = J[sc]; A.text(0.97, 0.96, f"ρ(|Δ|, d) = {r['rho']:.2f}, p = {r['p']:.2f}, n = {r['n']}", transform=A.transAxes, ha='right', va='top', fontsize=7)
fig.text(0.02, 0.01, 'Filled = significant (single-hole |Δ| > 1.96 se; cross-hole |Δ| > combined Theis 95% half-width); open = not significant; '
         'blue increase, orange decrease.\nGrey band / dashed: pressure reach during stimulation (largest distance of a responding PRP interval, HS range / median).\n'
         'Cross-hole d = 0 when an end is a stimulated interval.', fontsize=6.3, va='bottom')
fig.tight_layout(rect=(0, 0.09, 1, 1)); fig.savefig(OUTF + '.png', dpi=250); fig.savefig(OUTF + '.pdf'); print('written', OUTF)
