"""A4 key summary figures (descriptive presentation of frozen results; tags p2m-*/p3-*-results-20261215).
fig1 robustness overview; fig2 connectivity through the stimulation sequence; fig3 model vs field (post-stimulation tests).
Writes figures_out/a4_fig{1,2,3}_*.png (asserts they do not exist)."""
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
rows.append(('Most important stimulation (Phase 3)', ['not resolved'] * 2, [None, None], True, True))
ft = lambda m, v, k: P3[m]['field_test'][v][k]
rows.append(('Field test (ii): diffusivity change', [f"{ft(m,'A','dlogD_model_p10_p50_p90')[1]:.2f} vs {ft(m,'A','dlogD_field'):.2f}" for m in COL], [False, False], True, None))
rows.append(('Field test (iii): interval T change', [f"RMS {ft(m,'A','iv_rms_median'):.2f}" for m in COL], [True, True], True, None))
rows.append(('Field test (i): new couplings S1-dominated', [ft(m, 'A', 'verdict_i').lower() for m in COL], [ft(m, 'A', 'verdict_i') == 'CONSISTENT' for m in COL], False, None))
rows.append(('S1 stimulations carry the gain (P4)', [f"{P3[m]['predictions']['A']['P4_S1_share_of_positive_LOO']:.2f}" for m in COL], [False, False], True, None))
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
        ax.text(x0 + 0.6, y + 0.35, {True: 'yes', False: 'no', 'partly': 'partly', None: '–'}[v], ha='center', va='center', fontsize=7.6)
ax.text(0.05, -0.15, 'Green = supported / consistent / yes; amber = partly; red = not; grey = not applicable. Both models are sensitivity cases (A2); '
        'tunnel-robust = direction unchanged with tunnel skin −1 log and with a 0.5 m drained zone.', fontsize=7, color='#555555')
ax.set_title('Connectivity readings and Phase 3 results on both baseline models: what is robust', loc='left')
fig.tight_layout(); fig.savefig(out('a4_fig1_robustness.png'), dpi=200); plt.close(fig)

# ---------- fig 2: connectivity through the sequence
fig, axs = plt.subplots(1, 3, figsize=(12.5, 3.9))
steps = ['base'] + ORDER
for m in COL:
    seeds = sorted({int(os.path.basename(p).split('_')[1][1:]) for p in glob.glob(f'out/p3_{m}/steps_r*_A_base.json')})
    for ax, (var, pat, ls, lab) in zip(axs[:2], [('A', 'steps_r{s}_A_{st}', '-', 'local patch (A)'), ('B', 'steps_r{s}_B_{st}', '-', 'Villiger-size patch (B)')]):
        C = np.array([[L(f'out/p3_{m}/' + pat.format(s=s, st=st) + '.json')['C'] for st in steps] for s in seeds])
        dC = C - C[:, :1]; x = np.arange(len(steps))
        ax.fill_between(x, np.percentile(dC, 10, 0), np.percentile(dC, 90, 0), color=COL[m], alpha=0.15, lw=0)
        ax.plot(x, np.median(dC, 0), color=COL[m], lw=2, marker='o', ms=3.5, label=f'{LAB[m]} (median, 10–90 % of {len(seeds)} networks)')
        ax.set_xticks(x); ax.set_xticklabels(['baseline'] + ORDER); ax.set_title(f"{'ab'[['A','B'].index(var)]}  Connectivity gain C, {lab}", loc='left')
        ax.set_ylabel('ΔC = Δ log T*_IP(25 m), median over intervals'); ax.axhline(0, color='#bbbbbb', lw=0.7)
    L90 = np.array([[np.median([v['L90'] for v in L(f'out/p3_{m}/steps_r{s}_A_{st}.json')['M2'].values()]) for st in steps] for s in seeds]) * 100
    axs[2].plot(np.arange(len(steps)), np.median(L90, 0), color=COL[m], lw=2, marker='o', ms=3.5, label=LAB[m])
    axs[2].fill_between(np.arange(len(steps)), np.percentile(L90, 10, 0), np.percentile(L90, 90, 0), color=COL[m], alpha=0.15, lw=0)
axs[2].set_xticks(range(len(steps))); axs[2].set_xticklabels(['baseline'] + ORDER); axs[2].set_ylim(0, None)
axs[2].set_title('c  Backbone L90 (local patch A)', loc='left'); axs[2].set_ylabel('% of fracture length carrying 90 % of flow')
for ax in axs[:2]: ax.set_ylim(-0.1, 1.0)
axs[0].legend(frameon=False, fontsize=7.5, loc='upper left'); axs[2].legend(frameon=False, fontsize=7.5)
fig.suptitle('Phase 3 on both models: prescribed stimulation (H-Δb) barely changes connectivity, and the backbone stays the same', x=0.01, ha='left', fontweight='bold', fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(out('a4_fig2_sequence.png'), dpi=200); plt.close(fig)

# ---------- fig 3: model vs field after stimulation
fig, axs = plt.subplots(1, 2, figsize=(11, 3.9)); VARS = [('A', 'local (A)'), ('A+C4', 'A + C4'), ('B', 'patch (B)'), ('replayA', 'replay of measured gains')]
fieldD = P3['mb']['field_test']['A']['dlogD_field']; fieldN = P3['mb']['field_test']['A']['field_gained_same_pairs']
for k, (v, lab) in enumerate(VARS):
    for j, m in enumerate(COL):
        R = [L(p) for p in sorted(glob.glob(f'out/p3_{m}/field_r*_{v}.json'))]; R = [r for r in R if r.get('representable', True)]
        if not R: continue
        dD = [float(np.nanmedian([r['logD_post'][p] - r['logD_pre'][p] for p in r['logD_pre'] if p in r['logD_post']])) for r in R]
        nc = [sum(1 for p in r['dp_end_pre'] if r['dp_end_pre'][p] < 0.03 and r['dp_end_post'][p] >= 0.03) for r in R]
        xx = k + (j - 0.5) * 0.3
        axs[0].scatter(np.full(len(dD), xx) + np.random.default_rng(k * 7 + j).uniform(-0.05, 0.05, len(dD)), dD, color=COL[m], s=14, alpha=0.7, label=LAB[m] if k == 0 else None)
        axs[0].hlines(np.median(dD), xx - 0.12, xx + 0.12, color=COL[m], lw=2)
        axs[1].scatter(np.full(len(nc), xx) + np.random.default_rng(k * 11 + j).uniform(-0.05, 0.05, len(nc)), nc, color=COL[m], s=14, alpha=0.7, label=LAB[m] if k == 0 else None)
        axs[1].hlines(np.median(nc), xx - 0.12, xx + 0.12, color=COL[m], lw=2)
axs[0].axhline(fieldD, color='black', lw=1.4, ls='--'); axs[0].text(3.45, fieldD + 0.01, f'field {fieldD:.2f} (×{10**fieldD:.1f})', ha='right', va='bottom', fontsize=8)
axs[1].axhline(fieldN, color='black', lw=1.4, ls='--'); axs[1].text(3.45, fieldN + 0.2, f'field {fieldN}', ha='right', va='bottom', fontsize=8)
for ax, t, yl in zip(axs, ['a  Diffusivity change of existing pairs (median per network)', 'b  New couplings (pairs gaining a response)'],
                     ['Δ log D (post − pre)', 'number of pairs']):
    ax.set_xticks(range(len(VARS))); ax.set_xticklabels([l for _, l in VARS]); ax.set_title(t, loc='left'); ax.set_ylabel(yl); ax.legend(frameon=False, fontsize=7.5, loc='upper left')
axs[0].set_ylim(-0.05, 0.55); axs[1].set_ylim(-0.5, max(fieldN + 3, 8))
fig.suptitle('Post-stimulation tests: the models reproduce the interval gains but not the network-wide change', x=0.01, ha='left', fontweight='bold', fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(out('a4_fig3_field.png'), dpi=200); plt.close(fig); print('done')
