"""Schematic of the DFN modelling workflow: field data, forward modelling, inversion (INV1), and how the two inform each other.
  python fig_workflow_schematic.py -> figures_out/workflow_schematic[_k].png/.pdf"""
import os, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, 'figures_out')
fig = plt.figure(figsize=(7.4, 7.0)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis('off')
C = dict(data=('#f2f2f2', '#8a8a8a'), fwd=('#e8f1fa', '#4a7fb5'), inv=('#fbeceb', '#c0504d'), out=('#eef6ea', '#5b9a47'))
def box(x, y, w, h, title, body, kind, fs=5.6):
    fc, ec = C[kind]; ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.2,rounding_size=1.0', fc=fc, ec=ec, lw=0.8))
    ax.text(x + 1.0, y + h - 1.0, title, fontsize=fs + 0.6, fontweight='bold', va='top')
    ax.text(x + 1.0, y + h - 3.5, body, fontsize=fs, va='top', color='0.15', linespacing=1.3)
def arr(x0, y0, x1, y1, c='0.35', lw=0.8, rad=0.0):
    ax.annotate('', (x1, y1), (x0, y0), arrowprops=dict(arrowstyle='-|>', color=c, lw=lw, mutation_scale=7, shrinkA=0, shrinkB=0, connectionstyle=f'arc3,rad={rad}'))
def lab(x, y, s, c, fs=5.1): ax.text(x, y, s, fontsize=fs, color=c, ha='center', va='center', linespacing=1.2)
cF, cI = C['fwd'][1], C['inv'][1]
# field data
box(22, 89, 56, 10, 'Field data', 'Site: borehole fractures, fault zones S1 and S3, tunnel geometry\n'
    'Cross-hole constant-rate tests pre and post stimulation $\\rightarrow$ Theis T, S (derivative-based windows), $\\Delta p$/Q', 'data')
ax.text(20, 85.2, 'FORWARD MODELLING', fontsize=8, fontweight='bold', color=cF, ha='center')
ax.text(80, 85.2, 'INVERSION (INV1)', fontsize=8, fontweight='bold', color=cI, ha='center')
H = 11; Y = [71, 57, 43, 29, 15]
F = ['A1  DFN geometry ensemble|2D, 24 realisations: deterministic fault\nzones + stochastic background fractures',
     'A2  Hydraulic properties|aperture $\\rightarrow$ T, S; stimulation scenarios\nv9, v11, v12 as competing hypotheses',
     'A3  Transient flow solver|field rates and durations, tunnel BC,\nwellbore storage; about 3 s per run',
     'A4  Synthetic test curves|same Theis fits and time windows\nas the field (like for like)',
     'A5  Hypothesis and mechanism tests|scenarios vs field (held-out yardsticks);\ncritical paths, bottlenecks, diversion']
V = ['B1  Parameterisation|9 elements $\\times$ (T, S) log multipliers\n+ tunnel skin; background fixed',
     'B2  Twin test|synthetic truth $\\rightarrow$ what is resolvable\n(4 of 19); blind spots S1.2, S1.3',
     'B3  Stage 1: natural state|fit pre data (19 unknowns), multi-start;\ngate G1 on held-out PRP pairs',
     'B4  Stage 2: stimulation changes|fit post data (18 changes),\nstage-1 state fixed',
     'B5  Checks and rules|double difference, independent fit, prior,\nnoise floor; R1 adequacy, R2, R3 prediction']
for y, f, v in zip(Y, F, V):
    box(2, y, 36, H, *f.split('|'), 'fwd'); box(62, y, 36, H, *v.split('|'), 'inv')
for y0, y1 in zip(Y[:-1], Y[1:]): arr(20, y0, 20, y1 + H); arr(80, y0, 80, y1 + H)
arr(34, 89, 34, 82.2, c='0.45'); ax.text(35, 85.6, 'geometry', fontsize=5, color='0.4', ha='left', va='center')
arr(66, 89, 66, 82.2, c='0.45'); ax.text(65, 85.6, 'data vector (PRP pairs held out)', fontsize=5, color='0.4', ha='right', va='center')
# exchanges (centre lane, x 38-62)
m = lambda i: Y[i] + H / 2
arr(38.3, m(0), 61.7, m(0), c=cF, lw=1.0); lab(50, m(0) + 3.0, 'ensemble; sensitivity runs fix the\nbackground and choose the elements', cF)
arr(38.3, m(1), 61.7, m(1), c=cF, lw=1.0); lab(50, m(1) + 3.0, 'forward runs with a known truth', cF)
arr(38.3, m(2) + 1.8, 61.7, m(2) + 1.8, c=cF, lw=1.0); lab(50, m(2) + 4.3, 'every misfit evaluation = 1 forward run', cF)
arr(61.7, m(2) - 1.8, 38.3, m(2) - 1.8, c=cI, lw=1.0); lab(50, m(2) - 4.5, 'calibrated natural state replaces\nthe uncalibrated v11 baseline', cI)
arr(61.7, m(3), 38.3, m(3), c=cI, lw=1.0); lab(50, m(3) + 3.0, '"no change" reference: test-design\neffect on $\\Delta$log D (null tests)', cI)
arr(61.7, m(4) + 1.8, 38.3, m(4) + 1.8, c=cI, lw=1.0); lab(50, m(4) + 4.5, 'model error $\\approx$ 0.3, resolved vs blind\nelements: where mechanisms are testable', cI)
arr(38.3, m(4) - 1.8, 61.7, m(4) - 1.8, c=cF, lw=1.0); lab(50, m(4) - 4.5, 'mechanisms $\\rightarrow$ better parameterisation\n(e.g. merge S3.1 + intervals)', cF)
# output
box(14, 1, 72, 9, 'Interpretation and next steps', 'T increase along the S3.1 / stimulated-interval paths; which element carries it is not unique.\n'
    'Next: adjoint localisation per pair (forward $\\times$ adjoint field); full-curve inversion with $\\sigma_{model}$ $\\approx$ 0.3.', 'out', fs=5.4)
arr(20, Y[-1], 30, 10.3); arr(80, Y[-1], 70, 10.3)
stem = os.path.join(FIG, 'workflow_schematic'); k = 1
while os.path.exists(stem + '.png'): stem = os.path.join(FIG, f'workflow_schematic_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
print('written', stem)
