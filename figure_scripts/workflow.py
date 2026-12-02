import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig = plt.figure(figsize=(7.2, 7.75)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 107.5); ax.axis('off')
C = dict(field=('#fdf1e2', '#c8781e'), local=('#e8f1fb', '#2a6fb5'), net=('#eef6ea', '#4a8a3a'), model=('#f1edf9', '#6a52a8'), test=('#fbeaea', '#b5443a'), out=('#f4f4f2', '#333333'))
def box(x, y, w, h, kind, title, body, fs=6.6, tfs=7.6, badge=None, ls='-'):
    f, e = C[kind]
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.25,rounding_size=1.2', fc=f, ec=e, lw=1.1, ls=ls))
    ax.text(x + 1.2, y + h - 1.3, title, fontsize=tfs, weight='bold', color=e, va='top', ha='left')
    ax.text(x + 1.2, y + h - 4.6, body, fontsize=fs, va='top', ha='left', linespacing=1.32, color='#222')
    if badge:
        ax.add_patch(Circle((x + w - 2.2, y + h - 2.2), 1.7, fc=e, ec='none')); ax.text(x + w - 2.2, y + h - 2.25, badge, color='white', fontsize=6.8, weight='bold', ha='center', va='center')
def arrow(x0, y0, x1, y1, label=None, c='#555', lx=0.8, ly=0, rad=0.0):
    ax.annotate('', (x1, y1), (x0, y0), arrowprops=dict(arrowstyle='-|>', color=c, lw=1.2, mutation_scale=9, connectionstyle=f'arc3,rad={rad}'))
    if label: ax.text((x0 + x1) / 2 + lx, (y0 + y1) / 2 + ly, label, fontsize=6.2, style='italic', color=c, va='center')
# ---- field data
ax.text(1, 105.8, 'FIELD DATA (Grimsel ISC, pre- and post-stimulation)', fontsize=7.6, weight='bold', color=C['field'][1])
W = 18.8; xs = [1 + i * (W + 0.95) for i in range(5)]
F = [('Pulse tests', 'k₀, k₁ at the 6\ninjection intervals;\nreal interval lengths\n(Brixel 2020b)'),
     ('Cross-hole tests', 'constant-rate, 7 sources,\n36 links; Theis T, S,\nD = T/S pre and post'),
     ('Stress & jacking', 'σ′ₙ on the shear zones;\njacking pressures, slip\n(Krietsch 2018, 2020)'),
     ('Seismicity', '5139 events, Mw;\nlocations of each\nstimulation\'s cloud'),
     ('Geology', 'S1/S3 fault traces;\nfracture density and T\nvariability (Brixel 2020a)')]
for i, (t, b) in enumerate(F): box(xs[i], 90.5, W, 13.2, 'field', t, b, badge=str(i + 1), fs=6.3)
# ---- A and B
box(1, 67.5, 47, 19, 'local', 'A  Local scale: single-fracture mechanism', 'uses 1, 3\n• k → aperture b (cubic law, real interval length)\n• Barton–Bandis closure at in-situ σ′ₙ, re-closed at\n   the jacking pressure\n• fit one permanent opening δ to all six intervals\n   → δ ≈ 80 µm (61–110), rms 0.08–0.13\n• closed form:  $k_1=(k_0^{1/3}+k_*^{1/3})^3$,  $k_*=\\Delta b^3/12L$\n   → inverse law, convergence, "permeability creation" k*')
box(51, 67.5, 48, 19, 'net', 'B  Network scale: field diagnostics', 'uses 2, 4\n• Theis split: S_app = path connectivity,\n   T = volume around the source\n• Δlog S_app per link falls with nearby seismicity\n   (p = 0.006); Δlog T does not\n• seismic moment does not scale with k*;\n   most slip aseismic\n→ seismicity marks connectivity change, not opening')
# ---- C
box(1, 45, 98, 18, 'model', 'C  Site-specific 2D DFN (hydromechanical, dfnhm)', 'uses 1, 2, 3, 5\n• section in the plane of INJ1, INJ2, PRP1–3; 17 intervals at projected midpoints; S1.0–S1.3, S3.1–S3.2 as fault cores\n• stochastic background fractures from the field density statistics; interval T conditioned on the pulse tests\n• Barton–Bandis closure at local σ′ₙ (jacking pressure near each injection, decaying with distance); storage = compliance + matrix Ss\n• field cross-hole protocol (real rates and durations); calibrate fault-zone T factor α and Ss on the pre-stimulation links\n   → α = 10⁴, Ss = 10⁻⁷ m⁻¹ match the field link T and S medians')
# ---- D
box(1, 26.5, 98, 14.5, 'model', 'D  Sequential stimulation (cumulative, field order)', '', fs=6.6)
seq = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
for i, h in enumerate(seq):
    x = 4 + i * 15.6; ax.add_patch(FancyBboxPatch((x, 31.2), 9.5, 4.3, boxstyle='round,pad=0.2,rounding_size=0.8', fc='white', ec=C['model'][1], lw=0.9))
    ax.text(x + 4.75, 33.35, h, ha='center', va='center', fontsize=7, weight='bold', color=C['model'][1])
    if i < 5: arrow(x + 9.9, 33.35, x + 15.4, 33.35, c=C['model'][1])
ax.text(3, 30.2, 'each stimulation, from the previous state:  + δ at the injection zone (from A)   + δ on fractures hosting that stimulation\'s events (4)\n'
        '+ closures elsewhere in the cloud   →  cross-hole tests repeated after every step (path snapshots)', fontsize=6.6, va='top', linespacing=1.35)
# ---- E
box(1, 8.5, 31.5, 13.5, 'test', 'E1  Link-by-link vs field', 'Δlog D, S, T on the 36 links\nvs field (B); 88 networks\nΔlog D: ρ = 0.50, p = 0.002\nmean +0.50 (field +0.43)', fs=6.4)
box(34.25, 8.5, 31.5, 13.5, 'test', 'E2  Null test', 'event clouds rotated about each\ninjection point (same count,\ndistance, shape): ρ = 0.04,\nmean +0.18; difference p < 0.001', fs=6.4)
box(67.5, 8.5, 31.5, 13.5, 'test', 'E3  Flowing backbones', 'pre / post / change: length\nunchanged, 10–15% re-routed\nacross the fault traces near\nthe HS4/HS5 clouds', fs=6.4)
box(1, 0.6, 98, 5.2, 'out', '', '', fs=6.6)
ax.text(50, 3.2, 'One permanent opening, placed on the structures that hosted the seismicity, explains the local permeability law (A)\nand the size and spatial pattern of the cross-hole diffusivity change (B, E).',
        ha='center', va='center', fontsize=6.9, weight='bold', linespacing=1.3)
# ---- arrows
arrow(24.5, 67.5, 24.5, 63.4, 'δ, Barton–Bandis\nparameters', c=C['local'][1], lx=1.2)
arrow(75, 67.5, 75, 63.4, 'link T, S medians\nfor calibration', c=C['net'][1], lx=1.2)
arrow(50, 45, 50, 41.4, c=C['model'][1])
arrow(16.75, 26.5, 16.75, 22.4, c=C['test'][1]); arrow(50, 26.5, 50, 22.4, c=C['test'][1]); arrow(83.25, 26.5, 83.25, 22.4, c=C['test'][1])
fig.savefig('workflow_methods.png', dpi=300); fig.savefig('workflow_methods.pdf'); fig.savefig('workflow_methods.svg')
