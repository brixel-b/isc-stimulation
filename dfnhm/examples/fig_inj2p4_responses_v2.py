"""INJ2-4 (61.8 h constant-rate test, pre-stimulation): observed vs simulated cross-hole responses at all 12 observation intervals,
M-B and v15 best fits of every admissible Phase 2b network (out/inj2p4_curves/*.npz). DESCRIPTIVE.
Two figures: lin-lin pressure; log-log pressure + derivative (dp/dln t). Shaded = derivative-based fitting window [ts, te] used in the
calibration. Field: binned record and derivative from rawcri_v12/v12_diag.pkl. Writes figures_out/inj2p4_responses_{lin,log}.png.
v2: y-limits set from the field record and the model medians (single outlier networks no longer stretch the axes; they run off-scale)."""
import os, sys, json, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import run_inv1_field as R
FO = os.path.join(H, 'figures_out'); OUTS = {k: os.path.join(FO, f'inj2p4_responses_{k}_v2.png') for k in ('lin', 'log')}
for p in OUTS.values(): assert not os.path.exists(p), p
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 8.5,
                     'axes.spines.top': False, 'axes.spines.right': False, 'xtick.color': '#444444', 'ytick.color': '#444444'})
COL = {'mb': '#8e44ad', 'v15': '#2a6fdb'}; LAB = {'mb': 'M-B (corrected v13)', 'v15': 'v15 (log-conditioned)'}
F = pd.read_csv(os.path.join(R.DATA, 'cri_paired_D_v12.csv')); F = F[F.source == 'inj2p4'].sort_values('r')
diag = pickle.load(open(os.path.join(R.DATA, 'rawcri_v12', 'v12_diag.pkl'), 'rb')); KEEP = R.KEEP
S = {m: np.load(os.path.join(H, 'out', 'inj2p4_curves', f'{m}.npz')) for m in COL}
nets = {m: sorted({k.split('|')[0] for k in S[m].files}, key=lambda s: int(s[1:])) for m in COL}
G = json.load(open(os.path.join(H, '..', 'field', 'site_geom.json')))['interval_offplane']
TG = 10 ** np.arange(0, np.log10(62 * 3600) + 1e-9, 0.05)          # common log-time grid, 20 per decade, 1 s to 62 h
def curve(m, n, o):
    t, dp = S[m][f'{n}|{o}|t'], S[m][f'{n}|{o}|dp']; pos = t > 0
    p = PchipInterpolator(np.log(t[pos]), dp[pos], extrapolate=False)(np.log(TG)); return p
def deriv(p):                                                      # dp / d ln t, centred over +-0.1 log10 cycle
    lt = np.log(TG); d = np.full_like(p, np.nan); L = 2
    d[L:-L] = (p[2 * L:] - p[:-2 * L]) / (lt[2 * L:] - lt[:-2 * L]); return d
for kind in ('lin', 'log'):
    fig, axs = plt.subplots(3, 4, figsize=(13, 8.6)); axs = axs.ravel()
    for ax, r in zip(axs, F.itertuples()):
        o = r.obs; ymax = []; g = diag.get((f'inj2p4-{o}', 'pre')); ts, te = float(r.ts_pre), float(r.te_pre)
        ax.axvspan(ts / 3600, te / 3600, color='#eeeeee', zorder=0)
        for m in COL:
            P = np.array([curve(m, n, o) for n in nets[m]]); med = np.nanmedian(P, 0); ymax.append(np.nanmax(med))
            if kind == 'lin':
                for p in P: ax.plot(TG / 3600, p, color=COL[m], lw=0.5, alpha=0.35)
                ax.plot(TG / 3600, med, color=COL[m], lw=1.8)
            else:
                for p in P: ax.loglog(TG / 3600, np.where(p > 0, p, np.nan), color=COL[m], lw=0.5, alpha=0.3)
                ax.loglog(TG / 3600, np.where(med > 0, med, np.nan), color=COL[m], lw=1.8)
                dm = np.nanmedian(np.array([deriv(p) for p in P]), 0); ax.loglog(TG / 3600, np.where(dm > 0, dm, np.nan), color=COL[m], lw=1.3, ls='--')
        if g:
            tb, pb = np.asarray(g['tb'], float), np.asarray(g['pb'], float); ok = (tb > 0) & np.isfinite(pb); ymax.append(np.nanmax(pb[ok]))
            if kind == 'lin': ax.plot(tb[ok] / 3600, pb[ok], 'o', ms=2.2, color='black', zorder=4)
            else:
                ok &= pb > 0; ax.loglog(tb[ok] / 3600, pb[ok], 'o', ms=2.4, color='black', zorder=4)
                td, d = np.asarray(g['td'], float), np.asarray(g['d'], float); okd = (td > 0) & np.isfinite(d) & (d > 0)
                ax.loglog(td[okd] / 3600, d[okd], '^', ms=2.4, mfc='white', mec='#444444', mew=0.7, zorder=4)
        use = 'held-out' if not KEEP(('inj2p4', o)) else 'fitted'; th = 'Theis fit' if np.isfinite(r.T0) else 'no Theis fit (Δp only)'
        ax.set_title(f"{o.upper()}  r = {r.r:.1f} m, {G.get(o, np.nan):+.1f} m off-section", loc='left')
        ax.text(0.02 if kind == 'lin' else 0.03, 0.96, f'{use}; {th}', transform=ax.transAxes, fontsize=6.8, color='#d1452f' if use == 'held-out' else '#555555', va='top')
        if kind == 'lin': ax.set_xlim(0, 62); ax.set_ylim(0, 1.25 * max(ymax))
        else: ax.set_xlim(1e-3, 70); ax.set_ylim(1e-2, 4 * max(ymax))
    for ax in axs[8:]: ax.set_xlabel('time since injection start (h)')
    for ax in axs[::4]: ax.set_ylabel('Δp (kPa)' if kind == 'lin' else 'Δp, dΔp/dln t (kPa)')
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], color='black', marker='o', ls='', ms=3, label='field Δp')]
    if kind == 'log': hs.append(Line2D([], [], color='#444444', marker='^', mfc='white', ls='', ms=3, label='field derivative'))
    for m in COL:
        hs.append(Line2D([], [], color=COL[m], lw=1.8, label=f'{LAB[m]}: median Δp ({len(nets[m])} networks, thin = each best fit)'))
        if kind == 'log': hs.append(Line2D([], [], color=COL[m], lw=1.3, ls='--', label=f'{LAB[m]}: median derivative'))
    hs.append(matplotlib.patches.Patch(color='#eeeeee', label='fitting window [ts, te]'))
    fig.legend(handles=hs, loc='lower center', ncol=3 if kind == 'log' else 4, frameon=False, fontsize=7.5)
    fig.suptitle(f"INJ2-4 constant-rate test (61.8 h, pre-stimulation): observed vs simulated cross-hole responses, {'linear' if kind == 'lin' else 'log-log'} scale",
                 x=0.01, ha='left', fontweight='bold', fontsize=10.5)
    fig.tight_layout(rect=(0, 0.07 if kind == 'log' else 0.045, 1, 0.97)); fig.savefig(OUTS[kind], dpi=200); plt.close(fig); print('saved', OUTS[kind])
