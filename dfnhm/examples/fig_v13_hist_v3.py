"""Histograms of pre-stimulation arrival time, log D, log T, log S: field vs the v13 calibrated model (realisations 3-8 pooled). Descriptive.
Field: cri_paired_D_v12.csv (T0, S0, D0 on the 23 usable pairs; arrival = ts_pre, first log-bin with dp >= 10 sigma, all 36 pairs).
Model: same definitions on the simulated curves (out/v13_curves): arrival = DF.diagnose ts with the field sigma of the pair and the field
window (cri_paired_D.csv window_s), T and S per metre x H (calibration convention), D = Theis D; arrival on all 36 pairs; T, S, D on the 23 usable pairs only (same pairs as the field, as in the calibration)."""
import os, sys, glob, json, pickle, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, os.path.join(HERE, '..'))
from dfnhm import derivfit as DF
OUT = 'figures_out/v13_hist_3'; assert not any(os.path.exists(OUT + e) for e in ('.png', '.pdf'))
P = pd.read_csv('../../data/cri_paired_D_v12.csv'); W = pd.read_csv('../../data/cri_paired_D.csv'); SG = pd.read_csv('../../data/field_sigma_v13.csv')
win = {(r.source, r.obs): float(r.window_s) for r in W.itertuples()}; sig = {(r.source, r.obs): float(r.sigma) for r in SG[SG.campaign == 'pre'].itertuples()}
C = {int(f.split('_r')[-1][:-4]): pickle.load(open(f, 'rb')) for f in sorted(glob.glob('out/v13_curves/curves_r*.pkl'))}
H = C[3]['cal']['H']; M = dict(ta=[], D=[], T=[], S=[]); n_resp = 0; n_all = 0
for k, c in C.items():
    for r in P.itertuples():
        p = (r.source, r.obs); n_all += 1; t, ob = c['curves']['pre'][r.source]; dp = np.asarray(ob[r.obs]); t = np.asarray(t)
        w = win.get(p, t[-1]); keep = (t > 0) & (t <= w * (1 + 1e-9))
        tw, dw = t[keep], dp[keep]                                   # resampled exactly as proto_domain_v13 (FEAT_GRID fixed) before diagnose
        tf = 10 ** ((np.arange(0, int(np.floor(np.log10(tw[-1]) * DF.NBIN)) + 1) + 0.5) / DF.NBIN); tf = tf[(tf >= 1.0) & (tf <= tw[-1])]
        from scipy.interpolate import PchipInterpolator
        g = DF.diagnose(tf, PchipInterpolator(np.log(tw), dw)(np.log(tf)) / 1e3, w, sigma=sig.get(p, 0.03))
        if g['ok']: M['ta'].append(g['ts']); n_resp += 1
        resp, D, S, T = c['links0'][p]
        if r.usable and resp and np.isfinite(T) and T > 0: M['T'].append(np.log10(T * H)); M['S'].append(np.log10(S * H)); M['D'].append(np.log10(D))
F = dict(ta=P.ts_pre.values, D=np.log10(P.D0.dropna().values), T=np.log10(P.T0.dropna().values), S=np.log10(P.S0.dropna().values))
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'legend.fontsize': 6})
fig, ax = plt.subplots(1, 4, figsize=(9.0, 2.9), gridspec_kw=dict(wspace=0.5)); FC, MC = '#333333', '#2a6fdb'
spec = [('ta', 'log10 arrival time (s)', True), ('D', 'log10 D (m²/s)', False), ('T', 'log10 T (m²/s)', False), ('S', 'log10 S (-)', False)]
for a, (k, lab, lg), L in zip(ax, spec, 'abcd'):
    a.set_box_aspect(1); f = np.log10(F[k]) if lg else F[k]; m = np.log10(M[k]) if lg else np.asarray(M[k])
    lo, hi = np.floor(min(f.min(), m.min()) * 2) / 2, np.ceil(max(f.max(), m.max()) * 2) / 2; b = np.arange(lo, hi + 0.25, 0.25)
    a.hist(m, bins=b, density=True, color=MC, alpha=0.35, label=f'model, 6 real. pooled (n = {len(m)})')
    a.hist(f, bins=b, density=True, histtype='step', color=FC, lw=1.3, label=f'field (n = {len(f)})')
    a.axvline(np.median(f), color=FC, lw=0.9, ls='--'); a.axvline(np.median(m), color=MC, lw=0.9, ls='--')
    a.set_xlabel(lab); a.set_ylabel('Density'); a.set_title(f"{L}  median Δ {np.median(m) - np.median(f):+.2f}", loc='left')
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.25))
fig.suptitle(f"Pre-stimulation: field vs v13 model (shift {C[3]['cal']['M14_SHIFT']:+.1f}, H {H:g} m, point). Dashed = medians. "
             f"Model responding pairs {n_resp}/{n_all} (arrival); T, S, D on the 23 usable pairs", y=1.04, fontsize=7.5)
fig.savefig(OUT + '.png', dpi=250, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight')
print(json.dumps({k: dict(field_med=float(np.median(np.log10(F[k]) if k == 'ta' else F[k])), model_med=float(np.median(np.log10(M[k]) if k == 'ta' else M[k])), nf=len(F[k]), nm=len(M[k])) for k in M}))
