"""v3: fixed axes y 1e-1..1e1 kPa, x 1e-2..80 h (Bernard 14:08); v2: header text on its own lines below the title (overlapped in v1). DESCRIPTIVE (15 Dec 2026, Bernard 14:05): field vs simulated Bourdet derivatives, pre and post, same pairs as the boundary-time figures.
Field: v12_diag (measured). Simulated: best network 36, pre and after the full sequence (variants A, B), field rates, processed like the
field data (out/sim_boundary). Absolute levels: model is 2D with the calibrated scaling factor and H, so only shape and timing are compared.
-> figures_out/field_vs_sim_boundary_{mb,v15}.png"""
import os, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.abspath(os.path.join(EX, '..', '..'))
plt.rcParams.update({'font.size': 7, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 7.5})
R = pd.read_csv(os.path.join(EX, 'out', 'field_boundary', 'pairs.csv')); R = R[R.source.isin(['inj1p1', 'inj2p4'])]
diag = pickle.load(open(os.path.join(ROOT, 'data', 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
NM = lambda s: s[:-2].upper() + s[-2].replace('p', '') + '-' + s[-1]; PRE, POST = '#333333', '#d95f02'; LAB = {'mb': 'M-B', 'v15': 'v15'}
for m in LAB:
    FN = os.path.join(EX, 'figures_out', f'field_vs_sim_boundary_{m}_v3.png'); assert not os.path.exists(FN)
    S = np.load(os.path.join(EX, 'out', 'sim_boundary', f'{m}.npz')); fig, axs = plt.subplots(4, 5, figsize=(13, 10.4)); axs = axs.ravel()
    for ax, x in zip(axs, R.itertuples()):
        s, o = x.pair.split('>'); k = x.pair; top = []
        for c, col in (('pre', PRE), ('post', POST)):
            g = diag[(f'{s}-{o}', c)]; td, d = np.asarray(g['td']) / 3600, np.asarray(g['d']); ok = d > 0
            ax.loglog(td[ok], d[ok], '-', color=col, lw=1.5, alpha=0.9); top.append(np.nanmax(d[ok]))
        if f'pre|{k}|td' in S:
            for st, col, ls in (('pre', PRE, '--'), ('A', POST, '--'), ('B', POST, ':')):
                td, d = S[f'{st}|{k}|td'] / 3600, S[f'{st}|{k}|d']; ok = d > 0; ax.loglog(td[ok], d[ok], ls, color=col, lw=1.2); top.append(np.nanmax(d[ok]))
        def dl(a, b): return np.log10(a / b)
        sim = []
        for v in ('A', 'B'):
            sim.append(f'{v} {dl(float(S[f"pre|{k}|tb"]), float(S[f"{v}|{k}|tb"])):+.2f}' if (f'pre|{k}|ok' in S and bool(S[f'pre|{k}|ok']) and bool(S[f'{v}|{k}|ok'])) else f'{v} –')
        fd = '–' if np.isnan(x.dlogtb1) else f'{x.dlogtb1:+.2f}'
        ax.set_title(f'{NM(s)} → {NM(o)}{"" if x.usable else " (not usable)"}\nΔlog t_b  field {fd} | sim {", ".join(sim)}', loc='left', fontsize=6.8)
        ax.set_ylim(1e-1, 1e1); ax.set_xlim(1e-2, 80)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for ax in axs[len(R):]: ax.axis('off')
    h = [Line2D([], [], color=PRE, lw=1.5, label='FIELD DATA, pre-stimulation'), Line2D([], [], color=POST, lw=1.5, label='FIELD DATA, post-stimulation'),
         Line2D([], [], color=PRE, lw=1.2, ls='--', label=f'SIMULATION ({LAB[m]}, network 36), pre'), Line2D([], [], color=POST, lw=1.2, ls='--', label='SIMULATION, post, variant A (shear zones)'),
         Line2D([], [], color=POST, lw=1.2, ls=':', label='SIMULATION, post, variant B (all intervals)')]
    fig.legend(handles=h, loc='center', bbox_to_anchor=(0.905, 0.16), frameon=True, edgecolor='#cccccc', fontsize=7.2)
    fig.supxlabel('time since injection start (h)'); fig.supylabel('Bourdet derivative (kPa)')
    fig.suptitle(f'Field data (solid) vs simulation (dashed/dotted), {LAB[m]} best network 36: cross-hole derivatives before and after stimulation', x=0.01, ha='left', fontweight='bold', fontsize=10)
    fig.text(0.01, 0.962, 'First 7 panels: INJ1-1 (pre 50, post 200 mL/min; derivatives not rate-normalised). Remaining 12: INJ2-4 (same rate). Field rates used in the simulations.\n'
             'Model is 2D (calibrated scaling factor, H), so absolute levels are indicative; compare shapes and timing. Δlog t_b = log10(t_b,pre / t_b,post), positive = earlier boundary after stimulation. Descriptive.',
             fontsize=6.8, color='#444444', va='top')
    fig.tight_layout(rect=(0.01, 0.01, 1, 0.92)); fig.savefig(FN, dpi=200); print(FN)
