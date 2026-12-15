"""DESCRIPTIVE (15 Dec 2026, Bernard 14:22): transient calibration plots, pre-stimulation tests. Field (v12_diag, measured, binned) vs
best network 36 of M-B and v15 with their best-fit Phase 2b parameters (out/sim_calib). Pressure (solid / markers) and Bourdet derivative
(dashed / thin), calibration window [ts, te] shaded. Fitted pairs = observation in an injection borehole (KEEP, variant B); held-out =
PRP observation intervals. Calibration was feature-based (windowed Theis log T, log S and log dp at window end), not a full-curve fit.
-> figures_out/calib_transient_{inj1p1,inj1p4,inj2p4,short}.png"""
import os, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.abspath(os.path.join(EX, '..', '..'))
plt.rcParams.update({'font.size': 7.5, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 8})
F = pd.read_csv(os.path.join(ROOT, 'data', 'cri_paired_D_v12.csv')); W = {f'{a}>{b}': (r.ts_pre, r.te_pre, bool(r.usable)) for a, b, r in zip(F.source, F.obs, F.itertuples())}
diag = pickle.load(open(os.path.join(ROOT, 'data', 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
S = {m: np.load(os.path.join(EX, 'out', 'sim_calib', f'{m}.npz')) for m in ('mb', 'v15')}; COL = {'mb': '#8e44ad', 'v15': '#2a6fdb'}; LAB = {'mb': 'M-B', 'v15': 'v15'}
NM = lambda s: s[:-2].upper() + s[-2].replace('p', '') + '-' + s[-1]
pairs = sorted({k.split('|')[0] for k in S['mb'].files if '|' in k})
GROUPS = {'inj1p1': ['inj1p1'], 'inj1p4': ['inj1p4'], 'inj2p4': ['inj2p4'], 'short': ['inj2p5', 'prp1p1', 'prp1p2', 'prp1p3']}
for g, srcs in GROUPS.items():
    FN = os.path.join(EX, 'figures_out', f'calib_transient_{g}.png'); assert not os.path.exists(FN)
    P = [p for p in pairs if p.split('>')[0] in srcs]; n = len(P); nc = 4; nr = int(np.ceil((n + 1) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(12.5, 2.9 * nr + 1.2)); axs = axs.ravel(); ymax, tmin, tmax = 0, np.inf, 0
    for ax, p in zip(axs, P):
        s, o = p.split('>'); key = (f'{s}-{o}', 'pre')
        if key in diag:
            gg = diag[key]; tb, pb, td, d = [np.asarray(gg[k], float) for k in ('tb', 'pb', 'td', 'd')]
            ok = pb > 0; ax.loglog(tb[ok] / 3600, pb[ok], 'o', ms=2.3, color='#222222', mfc='none', mew=0.6); ok = d > 0; ax.loglog(td[ok] / 3600, d[ok], '-', color='#888888', lw=0.9)
            ymax = max(ymax, np.nanmax(pb)); tmin = min(tmin, tb.min()); tmax = max(tmax, tb.max())
        for m in S:
            if f'{p}|tb' not in S[m]: continue
            tb, pb, td, d = [S[m][f'{p}|{k}'] for k in ('tb', 'pb', 'td', 'd')]
            ok = pb > 0; ax.loglog(tb[ok] / 3600, pb[ok], '-', color=COL[m], lw=1.3); ok = d > 0; ax.loglog(td[ok] / 3600, d[ok], '--', color=COL[m], lw=0.9)
            ymax = max(ymax, np.nanmax(pb)); tmax = max(tmax, tb.max())
        w = W.get(p)
        if w and np.isfinite(w[0]): ax.axvspan(w[0] / 3600, w[1] / 3600, color='#f2e6c9', alpha=0.6, lw=0, zorder=0)
        fit = not o.startswith('prp'); tag = 'FITTED' if fit else 'HELD-OUT'
        ax.set_title(f'{NM(s)} → {NM(o)}   [{tag}]' + ('' if (w is None or w[2]) else ' (not usable)') + ('' if key in diag else ' (no field record)'), loc='left', color='#222222' if fit else '#b35806', fontsize=7.6)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for ax in axs[:n]: ax.set_ylim(ymax * 1e-3, ymax * 2); ax.set_xlim(max(tmin / 3600 / 2, 1e-4), tmax / 3600 * 1.3)
    for ax in axs[n:]: ax.axis('off')
    h = [Line2D([], [], marker='o', ls='', ms=4, mfc='none', mec='#222222', label='FIELD DATA, pressure (pre-stimulation)'), Line2D([], [], color='#888888', lw=0.9, label='FIELD DATA, derivative'),
         Line2D([], [], color=COL['mb'], lw=1.3, label='SIMULATION M-B (net. 36), pressure'), Line2D([], [], color=COL['mb'], lw=0.9, ls='--', label='SIMULATION M-B, derivative'),
         Line2D([], [], color=COL['v15'], lw=1.3, label='SIMULATION v15 (net. 36), pressure'), Line2D([], [], color=COL['v15'], lw=0.9, ls='--', label='SIMULATION v15, derivative'),
         Patch(color='#f2e6c9', label='calibration window [ts, te]')]
    axs[n].legend(handles=h, loc='center', frameon=True, edgecolor='#cccccc', fontsize=7.2); axs[n].axis('off')
    fig.supxlabel('time since injection start (h)'); fig.supylabel('pressure change and derivative (kPa)')
    ttl = {'inj1p1': 'INJ1-1 test (50 mL/min, 28 h)', 'inj1p4': 'INJ1-4 test (3.2 h)', 'inj2p4': 'INJ2-4 test (666.7 mL/min, 62 h)', 'short': 'Short tests: INJ2-5, PRP1-1, PRP1-2, PRP1-3 (0.2–0.3 h)'}[g]
    fig.suptitle(f'Transient calibration plot — {ttl}: pre-stimulation field data vs best-fit simulations', x=0.01, ha='left', fontweight='bold', fontsize=10.5)
    fig.text(0.01, 1 - 0.5 / (2.9 * nr + 1.2), 'Calibration was feature-based (windowed Theis log T, log S, log dp at window end inside the shaded window), not a full-curve fit. Fitted = observation in an injection borehole; held-out = PRP intervals (A2 variant B).\n'
             'Best network 36 of each model with its best-fit parameters. Model is 2D (scaling factor, H): absolute levels follow from the calibration of log dp. Descriptive.', fontsize=7, color='#444444', va='top')
    fig.tight_layout(rect=(0.01, 0.01, 1, 1 - 1.0 / (2.9 * nr + 1.2))); fig.savefig(FN, dpi=200); print(FN)
