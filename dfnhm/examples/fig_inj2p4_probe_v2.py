"""v2: adds probe (d) all S +0.5 log; drops (b) to keep the panels readable. INJ2-4: probes of the early boundary (15 Dec): (a) S3 cores at pre-fit T, (b) all fault cores at pre-fit T, (c) all T -0.5 log.
Adapted from fig_inj2p4_bc.py. Original docstring: INJ2-4: effect of the tunnel boundary (DESCRIPTIVE; parameters from the Phase 2b best fits, NOT refitted without the tunnel).
Median over admissible networks of the simulated response at each observation interval, for three boundary settings:
tunnel (as calibrated: drained tunnel, TUN_BUF 1.5 m, no-flow edge) | edge (no tunnel, p0 on the 80 m domain edge) | noflow (no tunnel, closed edge).
Fig A: lin-lin pressure; Fig B: log-log derivative dp/dln t. Writes figures_out/inj2p4_bc_{lin,deriv}.png."""
import os, sys, json, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.interpolate import PchipInterpolator
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import run_inv1_field as R
FO = os.path.join(H, 'figures_out'); OUTS = {k: os.path.join(FO, f'inj2p4_probe_{k}_v2.png') for k in ('lin', 'deriv')}
for p in OUTS.values(): assert not os.path.exists(p), p
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 8.5,
                     'axes.spines.top': False, 'axes.spines.right': False})
COL = {'mb': '#8e44ad', 'v15': '#2a6fdb'}; LAB = {'mb': 'M-B', 'v15': 'v15'}
BCS = {'': ('-', 1.8, 'as fitted'), '_s3prior': ('--', 1.4, '(a) S3 cores at pre-fit T'), '_tminus05': (':', 1.8, '(c) all T −0.5 log'), '_splus05': ('-.', 1.6, '(d) all S +0.5 log')}
F = pd.read_csv(os.path.join(R.DATA, 'cri_paired_D_v12.csv')); F = F[F.source == 'inj2p4'].sort_values('r')
diag = pickle.load(open(os.path.join(R.DATA, 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
S = {(m, b): np.load(os.path.join(H, 'out', 'inj2p4_curves', f'{m}{b}.npz')) for m in COL for b in BCS}
TG = 10 ** np.arange(0, np.log10(62 * 3600) + 1e-9, 0.05)
def med(m, b, o):
    d = S[(m, b)]; nets = sorted({k.split('|')[0] for k in d.files}); P = []
    for n in nets:
        t, dp = d[f'{n}|{o}|t'], d[f'{n}|{o}|dp']; pos = t > 0; P.append(PchipInterpolator(np.log(t[pos]), dp[pos], extrapolate=False)(np.log(TG)))
    return np.nanmedian(np.array(P), 0)
def deriv(p):
    lt = np.log(TG); d = np.full_like(p, np.nan); L = 2; d[L:-L] = (p[2 * L:] - p[:-2 * L]) / (lt[2 * L:] - lt[:-2 * L]); return d
for kind in ('lin', 'deriv'):
    fig, axs = plt.subplots(3, 4, figsize=(13, 8.6)); axs = axs.ravel()
    for ax, r in zip(axs, F.itertuples()):
        o = r.obs; g = diag.get((f'inj2p4-{o}', 'pre')); ax.axvspan(r.ts_pre / 3600, r.te_pre / 3600, color='#eeeeee', zorder=0); ym = []
        for m in COL:
            for b, (ls, lw, _) in BCS.items():
                p = med(m, b, o)
                if kind == 'lin': ax.plot(TG / 3600, p, color=COL[m], ls=ls, lw=lw); ym.append(np.nanmax(p[TG <= 15 * 3600]))
                else: dd = deriv(p); ax.loglog(TG / 3600, np.where(dd > 0, dd, np.nan), color=COL[m], ls=ls, lw=lw)
        if g:
            tb, pb = np.asarray(g['tb'], float), np.asarray(g['pb'], float); ok = (tb > 0) & np.isfinite(pb)
            if kind == 'lin': ax.plot(tb[ok] / 3600, pb[ok], 'o', ms=2.2, color='black', zorder=4); ym.append(np.nanmax(pb[ok]))
            else:
                td, d = np.asarray(g['td'], float), np.asarray(g['d'], float); okd = (td > 0) & np.isfinite(d) & (d > 0)
                ax.loglog(td[okd] / 3600, d[okd], '^', ms=2.6, mfc='white', mec='black', mew=0.7, zorder=4)
        ax.set_title(f'{o.upper()}  r = {r.r:.1f} m', loc='left')
        if kind == 'lin': ax.set_xlim(0, 62); ax.set_ylim(0, 1.3 * max(ym))
        else: ax.set_xlim(1e-2, 70); ax.set_ylim(1e-1, 3e2)
    for ax in axs[8:]: ax.set_xlabel('time since injection start (h)')
    for ax in axs[::4]: ax.set_ylabel('Δp (kPa)' if kind == 'lin' else 'dΔp/dln t (kPa)')
    hs = [Line2D([], [], color='black', marker='o' if kind == 'lin' else '^', mfc='black' if kind == 'lin' else 'white', ls='', ms=3, label='field ' + ('Δp' if kind == 'lin' else 'derivative'))]
    hs += [Line2D([], [], color=COL[m], lw=1.6, label=f'{LAB[m]} (median of best fits)') for m in COL]
    hs += [Line2D([], [], color='#555555', ls=ls, lw=lw, label=lab) for ls, lw, lab in BCS.values()]
    hs.append(matplotlib.patches.Patch(color='#eeeeee', label='fitting window'))
    fig.legend(handles=hs, loc='lower center', ncol=5, frameon=False, fontsize=7.5)
    fig.suptitle('INJ2-4: what delays the boundary? Probes at the Phase 2b best fits (not refitted) — '
                 + ('pressure, linear scale' if kind == 'lin' else 'pressure derivative, log-log'), x=0.01, ha='left', fontweight='bold', fontsize=10)
    fig.tight_layout(rect=(0, 0.06, 1, 0.97)); fig.savefig(OUTS[kind], dpi=200); plt.close(fig); print('saved', OUTS[kind])
