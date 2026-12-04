"""v9 figure (visualisation, requested 4 Dec 2026): fractures coloured by the maximum pressure rise during the synthetic cross-hole tests,
held-out realisation 27, before and after stimulation (targeted zones, after HS1). Tests as run (field rate and duration per source,
INJ1.P1 50 -> 200 mL/min), transient, 12 steps per decade; segment value = max over time of the larger of its two node pressures."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, numpy as np
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_dpmax'))
sys.argv = ['x']
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
import sitesec as SS
from dfnhm.model import LinearTransient, decade_grid
SEED = int(os.environ.get('SEED', 27)); SRCS = ['inj2p4', 'inj1p4', 'inj1p1', 'prp1p3']
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.6})
def pmax(S, bz, src, post):
    m = S['model']; net = m.net; b, s = SS.insitu(S, bz); sol = LinearTransient(m, b=b, s=s)
    nm, q0, q1, dur = SS.SRC[src]; Q = SS.PD.FAC * (q1 if post else q0) * SS.PD.MLMIN / SS.cc.H; t = decade_grid(1.0, dur, 12)
    x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[src]]] = Q; mx = np.zeros(len(sol.free))
    for k in range(1, len(t)):
        dt = t[k] - t[k - 1]; x = sol.solve(dt, sol.Cf / dt * x + qv); mx = np.maximum(mx, x)
    p = np.zeros(len(net.nodes)); p[sol.free] = mx
    return np.maximum(p[net.seg_i], p[net.seg_j]) / 1e3, dur, Q
S = SS.setup(SEED); net = S['model'].net; bh = S['bh']; dl, _ = SS.v8_solve(S); bz1 = SS.v8_apply(S, dl, 'real', upto='HS1')
W = {k: net.nodes[net.wells[k]] for k in SS.IVS}; c = np.mean(list(W.values()), 0) + np.array([1.5, 0]); half = 20; FULL = os.environ.get('FULL') == '1'; cz = c.copy()
if FULL: c = np.array([SS.L / 2, SS.L / 2]); half = SS.L / 2
seg = np.stack([net.nodes[net.seg_i], net.nodes[net.seg_j]], axis=1); norm = LogNorm(0.1, 1000); cm = plt.get_cmap('inferno')
fig, ax = plt.subplots(2, len(SRCS), figsize=(2.05 * len(SRCS), 4.6), gridspec_kw=dict(wspace=0.04, hspace=0.12))
for j, src in enumerate(SRCS):
    for i, (post, bz) in enumerate(((False, S['bz']), (True, bz1))):
        v, dur, Q = pmax(S, bz, src, post); a = ax[i, j]; m = ~bh & (v > 0.1)
        a.add_collection(LineCollection(seg[~bh & ~m], colors='0.88', lw=0.3))
        k = np.argsort(v[m]); lc = LineCollection(seg[m][k], array=v[m][k], cmap=cm, norm=norm, lw=0.5 + 1.3 * np.clip(np.log10(v[m][k] / 0.1) / 4, 0, 1)); a.add_collection(lc)
        a.add_collection(LineCollection(seg[bh], colors='#257de0', lw=0.9))
        for kk, p in W.items(): a.plot(*p, '*' if kk == src else 'o', ms=(5 if FULL else 7) if kk == src else (1.6 if FULL else 2.5), mfc='#ffcc33' if kk == src else 'white', mec='k', mew=0.4, zorder=5)
        if FULL: a.add_patch(plt.Rectangle((cz[0] - 20, cz[1] - 20), 40, 40, fill=False, ec='#257de0', lw=0.6, ls='--'))
        a.set_xlim(c[0] - half, c[0] + half); a.set_ylim(c[1] - half, c[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        if i == 0: a.set_title(f"source {src[:4].upper()}.{src[4:].upper()}\n{SS.SRC[src][1]:.0f} → {SS.SRC[src][2]:.0f} mL/min, {dur / 3600:.1f} h" if SS.SRC[src][1] != SS.SRC[src][2] else f"source {src[:4].upper()}.{src[4:].upper()}\n{SS.SRC[src][1]:.0f} mL/min, {dur / 3600:.1f} h", fontsize=6.5)
        if j == 0: a.set_ylabel(['before stimulation', 'after stimulation\n(targeted zones)'][i], fontsize=7)
sb = 20 if FULL else 5; ax[0, 0].plot([c[0] - half + 2, c[0] - half + 2 + sb], [c[1] + half - 2 * (2 if FULL else 1)] * 2, 'k-', lw=1.5); ax[0, 0].text(c[0] - half + 2 + sb / 2, c[1] + half - (9.5 if FULL else 3.8), f'{sb} m', ha='center', fontsize=6, bbox=dict(fc='white', ec='none', pad=0.5, alpha=0.85))
cb = fig.colorbar(plt.cm.ScalarMappable(norm, cm), ax=ax, orientation='horizontal', fraction=0.035, pad=0.03, aspect=45); cb.set_label('maximum pressure rise during the test, Δp_max (kPa); grey: < 0.1 kPa')
fig.text(0.5, 0.005, f'held-out realisation {SEED}; star: source interval; circles: other intervals; blue: borehole intervals (line sources, H = 5 m); ' + ('full 80 × 80 m section (dashed: the 40 × 40 m zoom); outer edges at constant head;' if FULL else '40 × 40 m window of the 80 m section;') + f' absolute values follow the +4 log transmissivity shift', ha='center', fontsize=5.6)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / 'figures_out') + f'/v9_dpmax_seed{SEED}{"_full" if FULL else ""}.{e}', dpi=250, bbox_inches='tight')
print('done')
