"""v4 (Bernard 14:11): split by test (INJ1-1, INJ2-4) with axes chosen per test; one figure per model and test.
DESCRIPTIVE. Field (v12_diag, measured) vs best network 36 simulations (pre; after the full sequence, variants A and B; out/sim_boundary).
-> figures_out/field_vs_sim_{inj1p1,inj2p4}_{mb,v15}.png"""
import os, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.abspath(os.path.join(EX, '..', '..'))
plt.rcParams.update({'font.size': 7.5, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 8})
R = pd.read_csv(os.path.join(EX, 'out', 'field_boundary', 'pairs.csv'))
diag = pickle.load(open(os.path.join(ROOT, 'data', 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
NM = lambda s: s[:-2].upper() + s[-2].replace('p', '') + '-' + s[-1]; PRE, POST = '#333333', '#d95f02'; LAB = {'mb': 'M-B', 'v15': 'v15'}
TEST = {'inj1p1': dict(xlim=(1e-2, 40), ylim=(1e-1, 1.5e1), grid=(2, 4), size=(12, 6.6),
                       note='INJ1-1 test: pre 50 mL/min, post 200 mL/min (derivatives not rate-normalised, so post curves sit ~4x higher). The model is linear: the rate scales the curves but does not change their timing.'),
        'inj2p4': dict(xlim=(1e-2, 80), ylim=(2e-1, 5e1), grid=(3, 4), size=(12, 9.2),
                       note='INJ2-4 test: same rate pre and post (666.7 mL/min), 62 h records.')}
for src, P in TEST.items():
    Rs = R[R.source == src]
    for m in LAB:
        FN = os.path.join(EX, 'figures_out', f'field_vs_sim_{src}_{m}.png'); assert not os.path.exists(FN)
        S = np.load(os.path.join(EX, 'out', 'sim_boundary', f'{m}.npz')); fig, axs = plt.subplots(*P['grid'], figsize=P['size']); axs = axs.ravel()
        for ax, x in zip(axs, Rs.itertuples()):
            s, o = x.pair.split('>'); k = x.pair
            for c, col in (('pre', PRE), ('post', POST)):
                g = diag[(f'{s}-{o}', c)]; td, d = np.asarray(g['td']) / 3600, np.asarray(g['d']); ok = d > 0
                ax.loglog(td[ok], d[ok], '-', color=col, lw=1.6, alpha=0.9)
            if f'pre|{k}|td' in S:
                for st, col, ls in (('pre', PRE, '--'), ('A', POST, '--'), ('B', POST, ':')):
                    td, d = S[f'{st}|{k}|td'] / 3600, S[f'{st}|{k}|d']; ok = d > 0; ax.loglog(td[ok], d[ok], ls, color=col, lw=1.3)
            sim = []
            for v in ('A', 'B'):
                ok_ = f'pre|{k}|ok' in S and bool(S[f'pre|{k}|ok']) and bool(S[f'{v}|{k}|ok'])
                sim.append(f'{v} {np.log10(float(S[f"pre|{k}|tb"]) / float(S[f"{v}|{k}|tb"])):+.2f}' if ok_ else f'{v} –')
            fd = '–' if np.isnan(x.dlogtb1) else f'{x.dlogtb1:+.2f}'
            ax.set_title(f'{NM(s)} → {NM(o)}{"" if x.usable else " (not usable)"}\nΔlog t_b  field {fd} | sim {", ".join(sim)}', loc='left', fontsize=7.5)
            ax.set_xlim(*P['xlim']); ax.set_ylim(*P['ylim'])
            for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
        for ax in axs[len(Rs):]: ax.axis('off')
        h = [Line2D([], [], color=PRE, lw=1.6, label='FIELD DATA, pre-stimulation'), Line2D([], [], color=POST, lw=1.6, label='FIELD DATA, post-stimulation'),
             Line2D([], [], color=PRE, lw=1.3, ls='--', label=f'SIMULATION ({LAB[m]}, network 36), pre'), Line2D([], [], color=POST, lw=1.3, ls='--', label='SIMULATION, post, variant A (shear zones)'),
             Line2D([], [], color=POST, lw=1.3, ls=':', label='SIMULATION, post, variant B (all intervals)')]
        if len(Rs) < len(axs): fig.legend(handles=h, loc='center', bbox_to_anchor=(0.875, 0.27), frameon=True, edgecolor='#cccccc', fontsize=7.5)
        else: fig.legend(handles=h, loc='lower center', ncol=5, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 0.0))
        fig.supxlabel('time since injection start (h)', y=0.035 if len(Rs) == len(axs) else 0.01); fig.supylabel('Bourdet derivative (kPa)')
        fig.suptitle(f'{NM(src)} test — field data (solid) vs simulation (dashed/dotted), {LAB[m]} best network 36', x=0.01, ha='left', fontweight='bold', fontsize=10.5)
        fig.text(0.01, 0.955, P['note'] + '\nModel is 2D (calibrated scaling factor, H): absolute levels indicative. Δlog t_b = log10(t_b,pre / t_b,post), positive = boundary earlier after stimulation; – = no boundary by the pre-registered rule. Descriptive.',
                 fontsize=7, color='#444444', va='top')
        fig.tight_layout(rect=(0.01, 0.05 if len(Rs) == len(axs) else 0.02, 1, 0.9)); fig.savefig(FN, dpi=200); print(FN)
