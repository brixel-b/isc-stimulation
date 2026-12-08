"""Paper version of the workflow schematic (double-column width, 180 mm): same structure as fig_workflow_schematic.py, minimal text.
  python fig_workflow_paper.py -> figures_out/workflow_paper[_k].png/.pdf"""
import os, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, 'figures_out')
plt.rcParams.update({'font.size': 6.5})
fig = plt.figure(figsize=(7.09, 4.6)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 65); ax.axis('off')
C = dict(data=('#f4f4f4', '#9a9a9a'), fwd=('#edf3fa', '#4a7fb5'), inv=('#fbefee', '#c0504d'), out=('#f0f6ec', '#5b9a47'))
def box(x, y, w, h, title, sub, kind):
    fc, ec = C[kind]; ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.15,rounding_size=0.8', fc=fc, ec=ec, lw=0.7))
    ax.text(x + w / 2, y + h * 0.64, title, fontsize=6.8, fontweight='bold', ha='center', va='center')
    ax.text(x + w / 2, y + h * 0.28, sub, fontsize=5.8, ha='center', va='center', color='0.3')
def arr(x0, y0, x1, y1, c='0.45', lw=0.7):
    ax.annotate('', (x1, y1), (x0, y0), arrowprops=dict(arrowstyle='-|>', color=c, lw=lw, mutation_scale=6, shrinkA=0, shrinkB=0))
cF, cI = C['fwd'][1], C['inv'][1]
box(30, 57, 40, 7, 'Field data', 'geology; cross-hole tests pre and post stimulation', 'data')
ax.text(15, 53.6, 'Forward modelling', fontsize=7.5, fontweight='bold', color=cF, ha='center')
ax.text(85, 53.6, 'Inversion', fontsize=7.5, fontweight='bold', color=cI, ha='center')
W, H = 28, 7; Y = [44, 35, 26, 17]
F = [('DFN ensemble', '24 stochastic realisations'), ('Transient simulation', 'field rates, tunnel, wellbore storage'),
     ('Synthetic test data', 'same fits and windows as field'), ('Hypothesis tests', 'scenarios, critical paths')]
V = [('Parameterisation', 'T, S multipliers per element'), ('Twin test', 'what is resolvable'),
     ('Stage 1: natural state', 'pre-stimulation data'), ('Stage 2: changes', 'post-stimulation data; checks')]
for y, f, v in zip(Y, F, V): box(1, y, W, H, *f, 'fwd'); box(71, y, W, H, *v, 'inv')
for y0, y1 in zip(Y[:-1], Y[1:]): arr(15, y0, 15, y1 + H); arr(85, y0, 85, y1 + H)
arr(36, 57, 22, 51.2); arr(64, 57, 78, 51.2)
m = lambda i: Y[i] + H / 2
def ex(i, d, s, off=0):
    y = m(i) + off; c = cF if d > 0 else cI
    (arr(29.4, y, 70.6, y, c, 0.9) if d > 0 else arr(70.6, y, 29.4, y, c, 0.9)); ax.text(50, y + 1.2, s, fontsize=5.8, color=c, ha='center', va='bottom')
ex(0, 1, 'geometry, sensitivity: choice of elements')
ex(1, 1, 'forward runs with known truth')
ex(2, 1, 'each misfit evaluation is a forward run', 1.6); ex(2, -1, 'calibrated natural state', -2.6)
ex(3, -1, 'no-change reference, resolvable elements, model error', 1.6); ex(3, 1, 'improved parameterisation', -2.6)
box(25, 3, 50, 7, 'Inferred stimulation changes', 'location, magnitude and uncertainty, held-out validation', 'out')
arr(15, 17, 30, 10.4); arr(85, 17, 70, 10.4)
stem = os.path.join(FIG, 'workflow_paper'); k = 1
while os.path.exists(stem + '.png'): stem = os.path.join(FIG, f'workflow_paper_{k}'); k += 1
for e in ('png', 'pdf', 'svg'): fig.savefig(f'{stem}.{e}', dpi=300, bbox_inches='tight')
print('written', stem)
