"""Synthetic scanlines perpendicular to fault cores in the v8 (= v7 base) network: in-situ T and hydraulic aperture of every fracture crossed,
vs off-fault distance (log-log), before stimulation and after v8a (patches only) / lambda = 4 m. Field: pulse-test intervals (x = 0 plotted at 0.03 m)
and Bernard's trend log T = -9.4 - 2.4 log x (+/- 1.9 log measured scatter)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', FIT_PROTO='v13', ALPHA='1e5', BG='1e4',
                  LINE='1', RATE_FAC='4', MATCH_SRC_DP='0', OMP_NUM_THREADS='1', OPEN_MODE='patch')
import sitesec as SS, kinematic as K
plt.rcParams.update({'font.size': 7.2, 'axes.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False})
SD = int(sys.argv[1]) if len(sys.argv) > 1 else 3; HALF = 15.0
S = SS.setup(SD); m = S['model']; net = m.net; fl = m.fluid; u = S['sub']
b0, _ = SS.insitu(S, S['bz']); dl, _ = SS.v8_solve(S); b1, _ = SS.insitu(S, SS.v8_apply(S, dl, 'real'))
SS.LAM = 4.0; b4, _ = SS.insitu(S, SS.v8_apply(S, dl, 'real')); SS.LAM = 0.0
P0, P1 = net.nodes[net.seg_i], net.nodes[net.seg_j]; core = S['core']; bh = S['bh']
tree = cKDTree(u['mid'][u['core'] & ~u['bh']])
def scan(o, n):
    """intersections of the scanline o + t n (|t| <= HALF) with all non-borehole segments: (distance to nearest core, segment id)"""
    d = P1 - P0; den = n[0] * d[:, 1] - n[1] * d[:, 0]; ok = np.abs(den) > 1e-12
    w = P0 - o; t = np.where(ok, (w[:, 0] * d[:, 1] - w[:, 1] * d[:, 0]) / np.where(ok, den, 1), np.nan); s = np.where(ok, (w[:, 0] * n[1] - w[:, 1] * n[0]) / np.where(ok, den, 1), np.nan)
    hit = ok & (np.abs(t) <= HALF) & (s >= 0) & (s <= 1) & ~bh; pts = o + np.outer(t[hit], n)
    x = tree.query(pts)[0]; x[core[hit]] = 0.0; return x, np.where(hit)[0]
# one transect per main zone: core sub-cell nearest the centre of the stimulated intervals; scanline perpendicular to the local core direction
c0 = np.mean([0.5 * (SS.IVSEG[SS.INJ[h]][0] + SS.IVSEG[SS.INJ[h]][1]) for h in SS.ORDER], 0); T = {}
for zn in ('S1.0', 'S1.1', 'S1.2', 'S3.1', 'S3.2'):
    k = SS.FNAMES.index(zn); sel = np.where((u['zone'] == k) & ~u['bh'])[0]; i = sel[np.argmin(np.hypot(*(u['mid'][sel] - c0).T))]
    sg = u['sid'][i]; dv = P1[sg] - P0[sg]; dv /= np.hypot(*dv); T[zn] = scan(u['mid'][i], np.array([-dv[1], dv[0]]))
F = pd.read_csv('/home/claude/rawcri/m14/pulse_tests_x.csv'); xf = np.where(F.x > 0, F.x, 0.03)
xx = np.logspace(np.log10(0.05), np.log10(HALF), 50); tr = -9.4 - 2.4 * np.log10(xx)
Tb = lambda b: np.log10(K.b_to_T(b, fl)); bT = lambda lt: K.T_to_b(10 ** lt, fl) * 1e6
fig, ax = plt.subplots(2, len(T), figsize=(9.4, 4.6), sharex=True, sharey='row', gridspec_kw=dict(wspace=0.12, hspace=0.12))
for j, (zn, (x, sid)) in enumerate(T.items()):
    xp = np.where(x > 0, x, 0.03)
    for r, f in enumerate((Tb, lambda b: b * 1e6)):
        a = ax[r, j]
        if r == 0: a.fill_between(xx, tr - 1.9, tr + 1.9, color='0.92', lw=0); a.plot(xx, tr, 'k--', lw=0.8); a.plot(xf, F.log_T, 'o', ms=2.2, mfc='none', mec='0.55', mew=0.5)
        else: a.fill_between(xx, bT(tr - 1.9), bT(tr + 1.9), color='0.92', lw=0); a.plot(xx, bT(tr), 'k--', lw=0.8); a.plot(xf, bT(F.log_T.values), 'o', ms=2.2, mfc='none', mec='0.55', mew=0.5)
        a.plot(xp, f(b0[sid]), 'o', ms=3.2, color='#1f5fc9', label='DFN pre', zorder=3)
        ch = np.abs(f(b1[sid]) - f(b0[sid])) > 1e-9; a.plot(xp[ch], f(b1[sid])[ch], 's', ms=3.6, mfc='none', mec='#d9480f', mew=0.9, label='after v8a (patches)', zorder=4)
        ch4 = np.abs(f(b4[sid]) - f(b0[sid])) > 1e-9; a.plot(xp[ch4], f(b4[sid])[ch4], 'x', ms=3.6, color='#2f9e5b', mew=0.9, label='after λ = 4 m', zorder=4)
        a.set_xscale('log')
        if r == 1: a.set_yscale('log'); a.set_xlabel('off-fault distance x (m)\n(x = 0 plotted at 0.03 m)')
    ax[0, j].set_title(f'across {zn} ({len(x)} fractures)', fontsize=7)
ax[0, 0].set_ylabel('log T (m²/s)'); ax[1, 0].set_ylabel('hydraulic aperture (µm)'); ax[0, 0].set_ylim(-14, -1.5); ax[1, 0].set_ylim(0.3, 5000)
h = [plt.Line2D([], [], marker='o', ls='none', color='#1f5fc9', ms=3.2), plt.Line2D([], [], marker='s', ls='none', mfc='none', mec='#d9480f', ms=3.6), plt.Line2D([], [], marker='x', ls='none', color='#2f9e5b', ms=3.6),
     plt.Line2D([], [], marker='o', ls='none', mfc='none', mec='0.55', ms=3), plt.Line2D([], [], ls='--', color='k', lw=0.8)]
fig.legend(h, ['DFN fracture, pre-stimulation (in situ)', 'after v8a, patches only (changed fractures)', 'after λ = 4 m (changed fractures)', 'pulse-test intervals (field)', 'field trend ± 1.9 log'], loc='upper center', ncol=5, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, 1.02))
fig.savefig(str(_ROOT / 'figures_out') + f"/transects_{os.environ.get('TSTRUCT', 'v7')}_seed{SD}.png", dpi=220, bbox_inches='tight')
for zn, (x, sid) in T.items():
    nc = x > 0; print(f'{zn}: core logT {Tb(b0[sid][~nc]).round(1).tolist()}; off-fault logT median {np.median(Tb(b0[sid][nc])):.1f}, at x>3 m median {np.median(Tb(b0[sid][nc & (x > 3)])):.1f}; n {nc.sum()}')
