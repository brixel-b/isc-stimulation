"""v6: legend repositioned (clipped in v5); v5: legend moved into the empty last panel (overlapped the subtitle in v4); v4: figure-level legend (data type, colours, dashed lines); v3: subtitle corrected (panel order); fig_boundary_time_v2.py is an empty file left by a failed shell command. Figure for the boundary-time check: derivatives pre/post with t_b (primary rule) marked. figures_out/field_boundary_time_v6.png"""
import os, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(H, '..', '..')); ROOT = os.path.abspath(os.path.join(EX, '..', '..'))
FN = os.path.join(EX, 'figures_out', 'field_boundary_time_v6.png'); assert not os.path.exists(FN)
plt.rcParams.update({'font.size': 7, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 7.5})
R = pd.read_csv(os.path.join(EX, 'out', 'field_boundary', 'pairs.csv')); R = R[R.source.isin(['inj2p4', 'inj1p1'])]
diag = pickle.load(open(os.path.join(ROOT, 'data', 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
NM = lambda s: s[:-2].upper() + s[-2] .replace('p', '') + '-' + s[-1]; CP = {'pre': '#555555', 'post': '#d95f02'}
fig, axs = plt.subplots(4, 5, figsize=(13, 10)); axs = axs.ravel()
for ax, x in zip(axs, R.itertuples()):
    s, o = x.pair.split('>')
    for c in ('pre', 'post'):
        g = diag[(f'{s}-{o}', c)]; td, d = np.asarray(g['td']) / 3600, np.asarray(g['d']); k = d > 0
        ax.loglog(td[k], d[k], '-', color=CP[c], lw=1.1, label=c)
        if getattr(x, f'ok1_{c}'): t = getattr(x, f'tb1_{c}') / 3600; ax.axvline(t, color=CP[c], ls='--', lw=0.8)
    t = '' if np.isnan(x.dlogtb1) else f'  Δlog t_b {x.dlogtb1:+.2f}'
    ax.set_title(f'{NM(s)} → {NM(o)}{"" if x.usable else " (not usable)"}{t}', loc='left', fontsize=7)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
for ax in axs[len(R):]: ax.axis('off')
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([], [], color=CP['pre'], lw=1.4, label='FIELD DATA, pre-stimulation'), Line2D([], [], color=CP['post'], lw=1.4, label='FIELD DATA, post-stimulation'),
    Line2D([], [], color='#555555', ls='--', lw=0.9, label='dashed: boundary arrival t_b')], loc='center', bbox_to_anchor=axs[-1].get_position().bounds if False else (0.905, 0.17), frameon=True, edgecolor='#cccccc', fontsize=7.5, ncol=1); fig.supxlabel('time since injection start (h)'); fig.supylabel('Bourdet derivative (kPa)')
fig.suptitle('FIELD DATA — tunnel-boundary arrival before (grey) and after (orange) stimulation: derivative maximum followed by a ≥30 % drop (dashed = t_b)', x=0.01, ha='left', fontweight='bold', fontsize=10)
fig.text(0.01, 0.955, 'First 7 panels: INJ1-1 (rate 50 → 200 mL/min, reported separately; derivatives not rate-normalised, so post is ~4× higher). Remaining 12: INJ2-4 (primary, same rate). Pre-registered rule (tag boundary-prereg-20261215).', fontsize=7.5, color='#444444')
fig.tight_layout(rect=(0.01, 0.01, 1, 0.94)); fig.savefig(FN, dpi=200); print(FN)
