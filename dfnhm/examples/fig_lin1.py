"""LIN1 figure (descriptive view of the frozen test): Q-normalised post-stimulation responses to INJ1.P1 at three rates."""
import os, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import lin1_inj1p1 as L
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'font.size': 7})
st = 'figures_out/lin1_fig'; k = 1
while os.path.exists(st + '.png'): st = f'figures_out/lin1_fig_{k}'; k += 1
S = json.load(open('figures_out/lin1_summary.json'))
P = ['inj1p1', 'inj2p3', 'inj2p4', 'inj1p3', 'prp1p3', 'inj1p4', 'inj2p5']
C = {'c': ('#9a9a9a', '33 mL/min (c)'), 'a': ('#2f6fad', '100 mL/min (a)'), 'd': ('#c0392b', '200 mL/min (d)')}
D = {r: L.load(r) for r in 'cad'}; t1 = L.tend('c')
fig, ax = plt.subplots(2, 4, figsize=(7.4, 3.9), gridspec_kw=dict(wspace=0.35, hspace=0.5))
for i, o in enumerate(P):
    a = ax.flat[i]
    for r in 'cad':
        t, p = D[r][L.col(o)]; tb, pb = L.binned(t, p, min(t1, L.tend(r)))
        m = pb > 0.3; a.plot(tb[m], pb[m] / L.Q[r], '-', color=C[r][0], lw=1.2, label=C[r][1])
    a.set_xscale('log'); a.set_yscale('log'); a.set_box_aspect(1)
    v = S['primary']['per_interval'][o]; tag = 'source' if o == 'inj1p1' else ('' if v['eligible'] else ' (not eligible)')
    a.set_title(f"{o[:-2].upper() + '.' + o[-2:].upper()} {tag}\nD(d−c) = {v['D_median']:+.2f}", fontsize=6.3, loc='left')
    a.tick_params(labelsize=5.5); from matplotlib.ticker import NullFormatter; a.xaxis.set_minor_formatter(NullFormatter()); a.yaxis.set_minor_formatter(NullFormatter())
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
    if i % 4 == 0: a.set_ylabel('Δp / Q (kPa per mL/min)', fontsize=6)
    if i >= 3: a.set_xlabel('time since start (s)', fontsize=6)
ax.flat[0].legend(fontsize=5.5, frameon=False, loc='upper left')
b = ax.flat[7]; b.axis('off')
b.text(0, 0.95, f"LIN1 (pre-registered)\nprimary D(200 vs 33) = {S['primary']['D']:+.2f}\nover {S['primary']['n_obs']} eligible observers\n\nreading: NONLINEAR\n(lower normalised response\nat the higher rate)\n\nsource Δp at 200 mL/min:\n{S['source_dp_200_kPa']:.0f} kPa (1.3 % of σ'n 4.6 MPa)\n\nd vs a: not determinable\n(test a too short for observers)\n\nCurves are parallel: a near-constant\noffset at the source and all observers.", fontsize=6, va='top')
for e in ('.png', '.pdf'): fig.savefig(st + e, dpi=300, bbox_inches='tight')
print('written', st)
