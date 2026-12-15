"""v3: figure-level legend (data type, colours, dashed lines); v2: y-range limited to 4 decades below the maximum; header text no longer overlaps the title. DESCRIPTIVE: simulated equivalent of field_boundary_time_v3.png for the best network (36) of M-B and v15 (pre, after the sequence
under variants A and B), same panels, same boundary-time rule. -> figures_out/sim_boundary_time_{mb,v15}.png"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
plt.rcParams.update({'font.size': 7, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 7.5})
R = pd.read_csv(os.path.join(EX, 'out', 'field_boundary', 'pairs.csv')); R = R[R.source.isin(['inj1p1', 'inj2p4'])]
NM = lambda s: s[:-2].upper() + s[-2].replace('p', '') + '-' + s[-1]; CS = {'pre': '#555555', 'A': '#d95f02', 'B': '#1b9e77'}
LAB = {'mb': 'M-B', 'v15': 'v15'}; summ = {}
for m in LAB:
    FN = os.path.join(EX, 'figures_out', f'sim_boundary_time_{m}_v3.png'); assert not os.path.exists(FN)
    d = np.load(os.path.join(EX, 'out', 'sim_boundary', f'{m}.npz')); fig, axs = plt.subplots(4, 5, figsize=(13, 10)); axs = axs.ravel(); vals = {'A': [], 'B': []}
    for ax, x in zip(axs, R.itertuples()):
        k = x.pair
        if f'pre|{k}|td' not in d: ax.set_title(f'{NM(k.split(">")[0])} → {NM(k.split(">")[1])}: not in model', loc='left', fontsize=7); ax.axis('off'); continue
        tt = {}
        for st in ('pre', 'A', 'B'):
            td, dd = d[f'{st}|{k}|td'] / 3600, d[f'{st}|{k}|d']; ok = dd > 0
            ax.loglog(td[ok], dd[ok], '-', color=CS[st], lw=1.1, label={'pre': 'pre', 'A': 'post A', 'B': 'post B'}[st])
            if bool(d[f'{st}|{k}|ok']): ax.axvline(float(d[f'{st}|{k}|tb']) / 3600, color=CS[st], ls='--', lw=0.8); tt[st] = float(d[f'{st}|{k}|tb'])
        top = max(float(np.nanmax(d[f'{st}|{k}|d'])) for st in ('pre', 'A', 'B')); ax.set_ylim(top * 1e-4, top * 3)
        lab = []
        for v in ('A', 'B'):
            if 'pre' in tt and v in tt: dl = np.log10(tt['pre'] / tt[v]); vals[v].append(dl); lab.append(f'{v} {dl:+.2f}')
            else: lab.append(f'{v} –')
        fl = '' if np.isnan(x.dlogtb1) else f' | field data {x.dlogtb1:+.2f}'
        ax.set_title(f'{NM(k.split(">")[0])} → {NM(k.split(">")[1])}\nΔlog t_b {", ".join(lab)}{fl}', loc='left', fontsize=6.8)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for ax in axs[len(R):]: ax.axis('off')
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=CS['pre'], lw=1.4, label=f'SIMULATION ({LAB[m]}, network 36), pre-stimulation'), Line2D([], [], color=CS['A'], lw=1.4, label='SIMULATION, after the sequence, variant A (shear zones)'),
        Line2D([], [], color=CS['B'], lw=1.4, label='SIMULATION, after the sequence, variant B (all intervals)'), Line2D([], [], color='#555555', ls='--', lw=0.9, label='dashed = boundary arrival t_b (colour = state)')],
        loc='upper right', bbox_to_anchor=(0.995, 0.985), frameon=True, edgecolor='#cccccc', fontsize=8); fig.supxlabel('time since injection start (h)'); fig.supylabel('Bourdet derivative, model (kPa; 2D-scaled, magnitude not comparable to field)')
    med = {v: (float(np.median(vals[v])), len(vals[v]), int(np.sum(np.array(vals[v]) > 0))) if vals[v] else None for v in vals}; summ[m] = med
    fig.suptitle(f'SIMULATED pre/post constant-rate tests, {LAB[m]} best network 36: pre (grey), after the sequence variant A (orange) and B (green)', x=0.01, ha='left', fontweight='bold', fontsize=10)
    fig.text(0.01, 0.965, 'Same panels and same pre-registered boundary rule as the field figure (dashed = derivative maximum followed by a ≥30 % drop).\nFirst 7: INJ1-1 (pre 50, post 200 mL/min); rest: INJ2-4. '
             + ' | '.join(f'{v}: median Δlog t_b {med[v][0]:+.2f} ({med[v][2]}/{med[v][1]} earlier)' if med[v] else f'{v}: no pair with a boundary in both' for v in ('A', 'B'))
             + '. Field (INJ2-4): +0.55, 9/9. Descriptive, post hoc.', fontsize=7, color='#444444', va='top')
    fig.tight_layout(rect=(0.01, 0.01, 1, 0.92)); fig.savefig(FN, dpi=200); print(FN, med)
