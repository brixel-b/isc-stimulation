"""DFN maps (descriptive): INV1 stage-2 transmissivity change per segment (left) and total ADJ1 sensitivity of the 36 cross-hole
responses (right), for two realisations to show the spread between networks. Reads frozen outputs only (out/adj1, out/inv1_field).
Change per segment = sum over INV1 elements of (length fraction of the segment in that element) x (stage-2 log10 T multiplier);
background is not inverted (0). Sensitivity = sum over pairs of |d log10 dp_obs(te) / d log10 T_segment|, pre-stimulation state.
  python fig_dfn_change_sens.py [SEED SEED] -> figures_out/dfn_change_sens[_k].png/.pdf"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import TwoSlopeNorm, LogNorm
from adjoint_loc_v1 import load_state
import inv1_core as I
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'font.size': 7})
SEEDS = [int(s) for s in sys.argv[1:3]] or [35, 27]
st = 'figures_out/dfn_change_sens'; k = 1
while os.path.exists(st + '.png'): st = f'figures_out/dfn_change_sens_{k}'; k += 1
TX = {'S1.0': 0.88, 'S1.1': 0.12, 'S1.2': 0.12, 'S1.3': 0.12, 'S3.1': 0.30, 'S3.2': 0.62}
STIM = ['inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1']
fig, ax = plt.subplots(len(SEEDS), 2, figsize=(7.0, 3.55 * len(SEEDS)), gridspec_kw=dict(wspace=0.62, hspace=0.30))
ax = np.atleast_2d(ax); norm_d = TwoSlopeNorm(vmin=-2, vcenter=0, vmax=2)
for i, seed in enumerate(SEEDS):
    Z = np.load(f'out/adj1/adj1_r{seed}.npz'); xy = Z['nodes']; si, sj = Z['seg_i'], Z['seg_j']; f = Z['felem'].astype(float)
    W = {w.split(':')[0]: int(w.split(':')[1]) for w in Z['wells']}; seg = np.stack([xy[si], xy[sj]], 1)
    x1, x2 = load_state(seed); dT = f[:, :I.NE] @ x2[:I.NE]
    keys = [kk for kk in Z.files if kk.startswith('pre|') and kk.endswith('|te|KT')]
    S = np.sum([np.abs(Z[kk].astype(float)) for kk in keys], axis=0)
    pts = np.array([xy[n] for n in W.values()]); lo, hi = pts.min(0) - 14, pts.max(0) + 14; c = (lo + hi) / 2; h = (hi - lo).max() / 2
    for j in range(2):
        a = ax[i, j]; a.add_collection(LineCollection(seg, colors='0.88', lw=0.25, zorder=0))
        if j == 0:
            m = np.abs(dT) > 0.02; o = np.argsort(np.abs(dT[m]))
            lc = LineCollection(seg[m][o], cmap='RdBu_r', norm=norm_d, lw=0.5 + 1.4 * np.clip(np.abs(dT[m][o]) / 2, 0, 1)); lc.set_array(dT[m][o])
            ttl = f'{"ac"[i]}  Realisation {seed}: INV1 change in log T (post − pre)'; lab = 'Δ log$_{10}$ T (stage-2 element multipliers)'
        else:
            vmax = np.percentile(S[S > 0], 99.9); vmin = vmax * 1e-4; m = S > vmin; o = np.argsort(S[m])
            lc = LineCollection(seg[m][o], cmap='viridis', norm=LogNorm(vmin=vmin, vmax=vmax), lw=0.4 + 1.6 * (np.log10(S[m][o] / vmin) / 4)); lc.set_array(S[m][o])
            ttl = f'{"bd"[i]}  Realisation {seed}: sensitivity of the 36 cross-hole responses'; lab = 'Σ |d log$_{10}$ Δp$_{obs}$ / d log$_{10}$ T| (pre)'
        a.add_collection(lc)
        for w, n in W.items():
            st_ = w in STIM; a.plot(*xy[n], 'v' if st_ else 'o', ms=3.6 if st_ else 2.6, mfc='k' if st_ else 'w', mec='k', mew=0.6, zorder=4)
            if st_ and i == 0 and j == 0: a.annotate(w.upper().replace('P', '.P'), xy[n], xytext=(3, 2), textcoords='offset points', fontsize=4.8)
        for ei, en in enumerate(I.ELEM[:6]):
            mm = f[:, ei] > 0.5
            if mm.any():
                P = seg[mm].reshape(-1, 2); P = P[(np.abs(P - c) <= h * 0.97).all(1)]
                if len(P): q = P[np.argmin(np.abs(P[:, 0] - (c[0] - h + TX[en] * 2 * h)))]; a.annotate(en, q, xytext=(0, 4), textcoords='offset points', fontsize=5.4, ha='center', fontweight='bold', bbox=dict(fc='w', ec='none', alpha=0.7, pad=0.4), color='#333333')
        a.set_xlim(c[0] - h, c[0] + h); a.set_ylim(c[1] - h, c[1] + h); a.set_aspect('equal'); a.set_box_aspect(1)
        a.set_xlabel('x along section (m)', fontsize=6); a.set_ylabel('y along section (m)', fontsize=6); a.tick_params(labelsize=5.5)
        for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
        a.set_title(ttl, fontsize=6.3, loc='left')
        cb = fig.colorbar(lc, ax=a, fraction=0.045, pad=0.02); cb.set_label(lab, fontsize=5.8); cb.ax.tick_params(labelsize=5.2)
fig.text(0.5, 0.015, 'INV1 calibrated states (tunnel BC). Left: length-weighted stage-2 element change; background not inverted (grey). Right: summed |sensitivity| over the 36 pairs at the field '
         'window end.\nTriangles: stimulated intervals; circles: monitoring intervals. Across the 14 networks, S3.1 increases in 12 (median +0.40, posterior SD 0.14: resolved). S1.0 increases in 11 (median +0.79) but is not resolved\n(posterior SD 0.52, 10–90 % −0.63 to +1.82); the other elements change sign between networks.',
         ha='center', fontsize=5.4, color='#555555')
for e in ('.png', '.pdf'): fig.savefig(st + e, dpi=300, bbox_inches='tight')
print('written', st)
