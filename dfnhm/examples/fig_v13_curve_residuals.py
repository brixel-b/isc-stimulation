"""Before a transient (full-curve) calibration: residuals of the current v13 calibrated model (shift 3.5, H 5 m, point; B0 boundary)
against the full field curves, pre-stimulation, inside the field fit windows - the quantities a curve fit would use (TW1 definition):
log10 dp and log10 Bourdet derivative (L 0.2) at fixed log-time points (20 per decade), field binned from the raw 1 Hz records, model =
median of realisations 3-8 (out/v13_curves). Descriptive.
fig 1  residual (model - field) vs time position in the window, all pairs pooled: dp and derivative, median and IQR per 0.1-window bin.
fig 2  per pair: RMS residual of log dp and log derivative, split early (first half of the window in log time) / late (second half)."""
import os, sys, glob, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, os.path.join(HERE, '..'))
from dfnhm import derivfit as DF
OUT = 'figures_out/v13_curve_residuals_1'; assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf'))
P = pd.read_csv('../../data/cri_paired_D_v12.csv'); RAW = '/home/claude/raw/precri/preCri/01_raw files'
C = {int(f.split('_r')[-1][:-4]): pickle.load(open(f, 'rb')) for f in sorted(glob.glob('out/v13_curves/curves_r*.pkl'))}
def field(src):
    D = {}
    for kind in ('inj', 'mon'):
        f = f'{RAW}/{src}/cri_{src}_{kind}_bu.txt'
        if os.path.exists(f):
            d = pd.read_csv(f, sep='\t'); t = d.e_time.values.astype(float)
            for c in d.columns[1:]: D[c.replace('_', '')] = (t, d[c].values.astype(float))
    return D
FD = {s: field(s) for s in P.source.unique()}; rows = []; pooled = []
for r in P.itertuples():
    if not (np.isfinite(r.ts_pre) and np.isfinite(r.te_pre)) or r.obs not in FD[r.source]: continue
    ts, te = float(r.ts_pre), float(r.te_pre)
    q = 10 ** ((np.arange(0, int(np.floor(np.log10(te) * DF.NBIN)) + 1) + 0.5) / DF.NBIN); q = q[(q >= ts) & (q <= te)]
    if len(q) < 6: continue
    t, x = FD[r.source][r.obs]; m = (t >= 1) & (t <= te * 1.05); tb, pb = DF.logbin(t[m], x[m], 1.0, te * 1.05); k = pb > 0
    if k.sum() < 6: continue
    fdp = np.exp(np.interp(np.log(q), np.log(tb[k]), np.log(pb[k]))); td, dd = DF.bourdet(tb[k], pb[k]); kk = dd > 0
    fdd = np.exp(np.interp(np.log(q), np.log(td[kk]), np.log(dd[kk]))) if kk.sum() > 3 else np.full(len(q), np.nan)
    Y = []
    for c in C.values():
        tt, ob = c['curves']['pre'][r.source]; tt = np.asarray(tt); pos = tt > 0; Y.append(PchipInterpolator(np.log(tt[pos]), np.asarray(ob[r.obs])[pos] / 1e3)(np.log(q)))
    mdp = np.median(Y, 0); md, mdd = DF.bourdet(q, np.maximum(mdp, 1e-9)); mdd = np.exp(np.interp(np.log(q), np.log(md), np.log(np.maximum(mdd, 1e-9)))) if len(md) else np.full(len(q), np.nan)
    u = (np.log(q) - np.log(ts)) / max(np.log(te) - np.log(ts), 1e-9)   # position in window, 0..1 (log time)
    rp = np.log10(np.maximum(mdp, 1e-6)) - np.log10(fdp); rd = np.log10(mdd) - np.log10(fdd)
    for a, b, c_ in zip(u, rp, rd): pooled.append((a, b, c_))
    e, l = u <= 0.5, u > 0.5; rms = lambda v: float(np.sqrt(np.nanmean(v ** 2))) if np.isfinite(v).any() else np.nan
    rows.append(dict(pair=f'{r.source.upper()}→{r.obs.upper()}', usable=bool(r.usable), dp_early=rms(rp[e]), dp_late=rms(rp[l]), d_early=rms(rd[e]), d_late=rms(rd[l]),
                     dp_bias=float(np.nanmedian(rp)), d_bias=float(np.nanmedian(rd))))
R = pd.DataFrame(rows); A = np.array(pooled)
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'legend.fontsize': 6})
fig = plt.figure(figsize=(7.6, 8.4)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.9], hspace=0.45, wspace=0.45)
BL, RD = '#2a6fdb', '#d1452f'
for j, (col, lab) in enumerate(((1, 'log10 dp: model − field'), (2, 'log10 derivative: model − field'))):
    a = fig.add_subplot(gs[0, j]); a.set_box_aspect(1); a.scatter(A[:, 0], A[:, col], s=1.5, color='#bdbdbd', lw=0, rasterized=True, label='points (all pairs)')
    bins = np.linspace(0, 1, 11); mid = 0.5 * (bins[1:] + bins[:-1]); med = [np.nanmedian(A[(A[:, 0] >= b0) & (A[:, 0] < b1), col]) for b0, b1 in zip(bins[:-1], bins[1:])]
    q1 = [np.nanpercentile(A[(A[:, 0] >= b0) & (A[:, 0] < b1), col], 25) for b0, b1 in zip(bins[:-1], bins[1:])]; q3 = [np.nanpercentile(A[(A[:, 0] >= b0) & (A[:, 0] < b1), col], 75) for b0, b1 in zip(bins[:-1], bins[1:])]
    a.fill_between(mid, q1, q3, color=BL, alpha=0.25, lw=0, label='IQR'); a.plot(mid, med, color=BL, lw=1.4, label='median'); a.axhline(0, color='#555555', lw=0.7, ls=':')
    a.set_ylim(-2.5, 2.5); a.set_xlabel('position in field fit window (0 = ts, 1 = te; log time)'); a.set_ylabel(lab); a.set_title('ab'[j] + ('  Pressure' if j == 0 else '  Derivative'), loc='left')
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=3)
a = fig.add_subplot(gs[1, :]); R = R.sort_values('dp_late'); y = np.arange(len(R))
for k_, (c, mk, lab, col) in enumerate((('dp_early', 'o', 'dp, early half', BL), ('dp_late', 's', 'dp, late half', BL), ('d_early', 'o', 'derivative, early half', RD), ('d_late', 's', 'derivative, late half', RD))):
    a.scatter(R[c], y + (k_ - 1.5) * 0.17, marker=mk, s=10, facecolors=col if 'late' in c else 'none', edgecolors=col, lw=0.8, label=lab)
a.axvline(0.1, color='#555555', lw=0.7, ls='--', label='model floor 0.1 log'); a.set_yticks(y, [p + (' *' if u else '') for p, u in zip(R.pair, R.usable)], fontsize=5.5)
a.set_xlabel('RMS residual (log10 units)'); a.set_title('c  Per pair, RMS residual in the window (* = usable pair)', loc='left'); a.legend(loc='lower right', fontsize=6)
fig.suptitle('v13 calibrated model vs full field curves, pre-stimulation (what a transient curve calibration would fit)', y=0.995, fontsize=8)
fig.savefig(OUT + '.png', dpi=220, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight')
print(len(R), 'pairs; median RMS dp early/late %.2f/%.2f, deriv early/late %.2f/%.2f; median bias dp %.2f deriv %.2f' % (R.dp_early.median(), R.dp_late.median(), R.d_early.median(), R.d_late.median(), R.dp_bias.median(), R.d_bias.median()))
