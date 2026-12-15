"""A4 key summary figures (descriptive presentation of frozen results; tags p2m-*/p3-*-results-20261215).
fig1 robustness overview; fig2 connectivity through the stimulation sequence; fig3 model vs field (post-stimulation tests).
Writes figures_out/a4_fig{1,2,3}_*.png (asserts they do not exist).
v2 (fig_a4_summary_v2.py): fig 1 only; attribution not tested for tunnel robustness ("not tested"), P4 labelled as variant A."""
import os, json, glob, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
H = os.path.dirname(os.path.abspath(__file__)); os.chdir(H); FO = 'figures_out'
plt.rcParams.update({'font.size': 8.5, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 9.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.color': '#444444', 'ytick.color': '#444444'})
COL = {'mb': '#8e44ad', 'v15': '#2a6fdb'}; LAB = {'mb': 'M-B', 'v15': 'v15'}; ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
def out(n): p = os.path.join(FO, n); assert not os.path.exists(p), p; return p
L = lambda p: json.load(open(p))
P2 = {m: L(f'{FO}/p2m_{m}_summary.json') for m in COL}; TU = {m: L(f'{FO}/p2m_{m}_tunnel_summary.json') for m in COL}; P3 = {m: L(f'{FO}/p3_{m}_summary.json') for m in COL}

# ---------- fig 1: robustness overview
G, Y, R_, N = '#caecc8', '#f9dca4', '#f9bebe', '#e0e0e0'
def cell(ok): return G if ok is True else (R_ if ok is False else (Y if ok == 'partly' else N))
rows = []
f = lambda m, k: P2[m][k]
rows.append(('Backbone not rerouted (L90 change, P2)', [f"{P3[m]['predictions']['A']['P2_dL90_median']:+.4f}" for m in COL], [True, True], True, True))
rows.append(('S1 intervals less connected (d_int, R3)', [f"{f(m,'R3')['n_networks']}/{f(m,'n')}" for m in COL], [True, True], True, False))
rows.append(('S1 constriction closer (invasion perc., R5)', [f"{f(m,'R5')['n_networks']}/{f(m,'n')}" for m in COL], [True, 'partly'], 'partly', True))
rows.append(('Seismic events on the backbone (R2)', [f"{f(m,'R2')['n_networks_above_p95']}/{f(m,'n')}" for m in COL], [True, 'partly'], 'partly', True))
rows.append(('Near percolation threshold (R1)', [f"p/pc {f(m,'R1')['p_pc_median']:.2f}" for m in COL], ['partly', False], False, None))
rows.append(('Pair bottleneck vs field ΔlogD (R4)', [f"ρ {f(m,'R4')['median_rho']:+.2f}" for m in COL], ['partly', 'partly'], True, True))
rows.append(('Most important stimulation (Phase 3)', ['not resolved'] * 2, [None, None], True, 'nt'))
ft = lambda m, v, k: P3[m]['field_test'][v][k]
rows.append(('Field test (ii): diffusivity change', [f"{ft(m,'A','dlogD_model_p10_p50_p90')[1]:.2f} vs {ft(m,'A','dlogD_field'):.2f}" for m in COL], [False, False], True, None))
rows.append(('Field test (iii): interval T change', [f"RMS {ft(m,'A','iv_rms_median'):.2f}" for m in COL], [True, True], True, None))
rows.append(('Field test (i): new couplings S1-dominated', [ft(m, 'A', 'verdict_i').lower() for m in COL], [ft(m, 'A', 'verdict_i') == 'CONSISTENT' for m in COL], False, None))
rows.append(('S1 stimulations carry the gain (P4, local A)', [f"{P3[m]['predictions']['A']['P4_S1_share_of_positive_LOO']:.2f}" for m in COL], [False, False], True, None))
fig, ax = plt.subplots(figsize=(10.5, 0.42 * len(rows) + 1.3)); ax.axis('off'); ax.set_xlim(0, 10.5); ax.set_ylim(0, len(rows) + 1.2)
hdr = [(5.1, 'M-B'), (6.7, 'v15'), (8.25, 'models agree'), (9.6, 'tunnel-robust')]
for x, t in hdr: ax.text(x, len(rows) + 0.55, t, ha='center', fontweight='bold', color=COL.get({'M-B': 'mb', 'v15': 'v15'}.get(t, ''), '#222222'))
for i, (lab, vals, oks, agree, tun) in enumerate(rows):
    y = len(rows) - 1 - i + 0.15
    ax.text(0.05, y + 0.35, lab, va='center', fontsize=8.5)
    for j, (v, ok) in enumerate(zip(vals, oks)):
        ax.add_patch(Rectangle((4.4 + 1.6 * j, y), 1.45, 0.7, color=cell(ok), lw=0)); ax.text(5.12 + 1.6 * j, y + 0.35, v, ha='center', va='center', fontsize=7.6)
    for k, (v, x0) in enumerate(((agree, 7.65), (tun, 9.0))):
        ax.add_patch(Rectangle((x0, y), 1.2, 0.7, color=cell(v), lw=0))
        ax.text(x0 + 0.6, y + 0.35, {True: 'yes', False: 'no', 'partly': 'partly', None: '–', 'nt': 'not tested'}[v], ha='center', va='center', fontsize=7.6)
ax.text(0.05, -0.15, 'Green = supported / consistent / yes; amber = partly; red = not; grey = not applicable. Both models are sensitivity cases (A2); '
        'tunnel-robust = direction unchanged with tunnel skin −1 log and with a 0.5 m drained zone.', fontsize=7, color='#555555')
ax.set_title('Connectivity readings and Phase 3 results on both baseline models: what is robust', loc='left')
fig.tight_layout(); fig.savefig(out('a4_fig1_robustness_v2.png'), dpi=200); plt.close(fig)

print('done')
