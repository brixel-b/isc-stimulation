"""v9 figure: fracture transmissivity maps of synthetic DFNs (held-out networks), pre-stimulation, post-stimulation (after HS1)
and change. Networks rebuilt from seed (checked identical to the saved runs). Seeds: lowest, median and highest per-link RMS vs field dlogD."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, glob, re, pickle, numpy as np
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_map'))
sys.argv = ['x']
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import sitesec as Z, kinematic as K, analyse_v7 as V
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.6})
R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f"out/concept_campaign/site{os.environ.get('V9TAG', '_v9_test')}_parts/patch_[0-9]*.pkl")}
def rms(s):
    A = V.arr(R, [s], 'HS1', 1)[0]; ok = V.U & np.isfinite(A); return np.sqrt(np.mean((A[ok] - V.fD[ok]) ** 2)) if ok.sum() >= 8 else np.inf
r = {s: rms(s) for s in R}; o = sorted((s for s in r if np.isfinite(r[s])), key=r.get); SEEDS = [o[0], o[len(o) // 2], o[-1]]
def segs(net, m): return np.stack([net.nodes[net.seg_i[m]], net.nodes[net.seg_j[m]]], axis=1)
fig, ax = plt.subplots(len(SEEDS), 3, figsize=(7.4, 2.55 * len(SEEDS)), gridspec_kw=dict(wspace=0.05, hspace=0.18))
cmT, cmD = plt.get_cmap('viridis'), plt.get_cmap('magma_r'); nT, nD = plt.Normalize(-10, -1), plt.Normalize(0, 3)
for row, sd in enumerate(SEEDS):
    S = Z.setup(sd); net = S['model'].net; fl = S['model'].fluid; dl, _ = Z.v8_solve(S); bz1 = Z.v8_apply(S, dl, 'real', upto='HS1')
    T0 = np.log10(K.b_to_T(Z.insitu(S, S['bz'])[0], fl)); T1 = np.log10(K.b_to_T(Z.insitu(S, bz1)[0], fl)); bh = S['bh']
    W = np.array([net.nodes[net.wells[w]] for w in Z.IVS]); P = np.array([net.nodes[net.wells[w]] for w in Z.INJ.values()]); c = W.mean(0) + np.array([1.5, 0]); half = 20
    for col, a in enumerate(ax[row]):
        m = ~bh
        if col < 2:
            v = (T0 if col == 0 else T1)[m]; k = np.argsort(v); lc = LineCollection(segs(net, m)[k], array=v[k], cmap=cmT, norm=nT, lw=0.35 + 1.6 * np.clip((v[k] + 10) / 9, 0, 1))
        else:
            d = (T1 - T0)[m]; k = np.argsort(d); g = d[k] > 0.01
            a.add_collection(LineCollection(segs(net, m)[k][~g], colors='0.85', lw=0.35))
            lc = LineCollection(segs(net, m)[k][g], array=d[k][g], cmap=cmD, norm=nD, lw=1.2)
        a.add_collection(lc); a.add_collection(LineCollection(segs(net, bh), colors='k', lw=0.6))
        a.plot(*W.T, 'o', ms=2.5, mfc='white', mec='k', mew=0.5); a.plot(*P.T, '*', ms=6, mfc='#ffcc33', mec='k', mew=0.4)
        a.set_xlim(c[0] - half, c[0] + half); a.set_ylim(c[1] - half, c[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        if row == 0: a.set_title(['pre-stimulation', 'post-stimulation (after HS1)', 'change Δlog T'][col], fontsize=8)
        if col == 0: a.set_ylabel(f'seed {sd}\n{["best", "median", "worst"][row]} interval-pair RMS {r[sd]:.2f}', fontsize=7)
        if col == 2: a.text(0.02, 0.02, f'{np.sum((T1 - T0)[~bh] > 0.01)} of {np.sum(~bh)} segments changed', transform=a.transAxes, fontsize=5.8)
    if row == 0: ax[0, 0].plot([c[0] - half + 2, c[0] - half + 7], [c[1] + half - 2] * 2, 'k-', lw=1.5); ax[0, 0].text(c[0] - half + 4.5, c[1] + half - 3.8, '5 m', ha='center', fontsize=6)
cb = fig.colorbar(plt.cm.ScalarMappable(nT, cmT), ax=ax[:, :2], orientation='horizontal', fraction=0.025, pad=0.02, aspect=40); cb.set_label('log T (m²/s), after the +4 calibration shift; clipped at −10 and −1')
cb = fig.colorbar(plt.cm.ScalarMappable(nD, cmD), ax=ax[:, 2], orientation='horizontal', fraction=0.025, pad=0.02, aspect=15); cb.set_ticks([0.5, 1, 1.5, 2, 2.5, 3]); cb.set_label('Δlog T (grey: no change)')
fig.text(0.5, 0.005, 'black lines: borehole intervals (line source); circles: monitoring intervals; stars: stimulated intervals. 40 × 40 m window of the 80 m domain.', ha='center', fontsize=5.8)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/v9_Tmaps.{e}', dpi=250, bbox_inches='tight')
print(SEEDS, [round(r[s], 2) for s in SEEDS], 'T0 range', np.percentile(T0[~bh], [1, 50, 99]).round(2))
