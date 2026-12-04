"""Animation (visualisation, requested 4 Dec 2026): synthetic INJ2.P4 cross-hole test (667 mL/min, 62.2 h) in held-out realisation 35,
pre-stimulation, full 80 x 80 m section. Left: fractures coloured by current pressure rise. Right: pressure at the injection interval and
the monitoring intervals, and flow (injection rate, outflow through the constant-head outer boundary, rate going into storage).
Time runs on a log scale (accelerated). Usage: python anim_inj2p4.py [frames|video]"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, numpy as np
MODE = sys.argv[1] if len(sys.argv) > 1 else 'video'
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_anim'))
sys.argv = ['x']
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm
from matplotlib.animation import FFMpegWriter
import sitesec as SS
from dfnhm.model import LinearTransient
SEED, SRC, NF, FPS, HOLD = int(os.environ.get('SEED', 35)), 'inj2p4', 300, 30, 60
S = SS.setup(SEED); m = S['model']; net = m.net; bh = S['bh']; b, s = SS.insitu(S, S['bz']); sol = LinearTransient(m, b=b, s=s)
nm, q0, q1, dur = SS.SRC[SRC]; Q = SS.PD.FAC * q0 * SS.PD.MLMIN / SS.cc.H
t = np.r_[0.0, np.logspace(0, np.log10(dur), NF)]
C = b ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, 1e-6); outer = np.zeros(len(net.nodes), bool); outer[np.asarray(net.outer_nodes)] = True
eb = outer[net.seg_i] ^ outer[net.seg_j]   # segments with exactly one end on the constant-head boundary
IV = [k for k in SS.IVS if k != SRC]; rec = [net.wells[SRC]] + [net.wells[k] for k in IV]
x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[SRC]]] = Q
P, PR, QO = [], [], []
for k in range(1, len(t)):
    dt = t[k] - t[k - 1]; x = sol.solve(dt, sol.Cf / dt * x + qv); p = np.zeros(len(net.nodes)); p[sol.free] = x
    P.append(np.maximum(p[net.seg_i], p[net.seg_j]) / 1e3); PR.append(p[rec] / 1e3)
    QO.append(np.sum(np.abs(C[eb] * (p[net.seg_i[eb]] - p[net.seg_j[eb]]))))
t = t[1:]; P, PR, QO = np.array(P), np.array(PR), np.array(QO) / Q
print('outflow/Q at end', QO[-1].round(3), 'max dp source kPa', PR[:, 0].max().round(1))
# ---- figure
W, H = 1920, 1080; dpi = 160
plt.rcParams.update({'font.size': 9, 'axes.linewidth': 0.7})
fig = plt.figure(figsize=(W / dpi, H / dpi), dpi=dpi, facecolor='white')
am = fig.add_axes([0.03, 0.12, 0.47, 0.76]); ap = fig.add_axes([0.58, 0.53, 0.39, 0.33]); aq = fig.add_axes([0.58, 0.12, 0.39, 0.30])
seg = np.stack([net.nodes[net.seg_i], net.nodes[net.seg_j]], axis=1); norm = LogNorm(0.1, 1000); cm = plt.get_cmap('inferno')
am.add_collection(LineCollection(seg[~bh], colors='0.90', lw=0.35, zorder=1))
live = LineCollection(seg[~bh], array=np.full((~bh).sum(), np.nan), cmap=cm, norm=norm, lw=1.0, zorder=2); am.add_collection(live)
am.add_collection(LineCollection(seg[bh], colors='#257de0', lw=1.0, zorder=3))
W2 = {k: net.nodes[net.wells[k]] for k in SS.IVS}
for k, pnt in W2.items(): am.plot(*pnt, '*' if k == SRC else 'o', ms=11 if k == SRC else 3, mfc='#ffcc33' if k == SRC else 'white', mec='k', mew=0.5, zorder=4)
am.set_xlim(0, SS.L); am.set_ylim(0, SS.L); am.set_aspect('equal'); am.set_xticks([]); am.set_yticks([])
am.plot([3, 23], [76, 76], 'k-', lw=2, zorder=5); am.text(13, 73.3, '20 m', ha='center', fontsize=8, zorder=5, bbox=dict(fc='white', ec='none', pad=0.5, alpha=0.85))
cb = fig.colorbar(plt.cm.ScalarMappable(norm, cm), cax=fig.add_axes([0.08, 0.075, 0.37, 0.018]), orientation='horizontal'); cb.set_label('pressure rise Δp (kPa); grey: < 0.1 kPa', fontsize=8)
ttl = fig.text(0.03, 0.955, '', fontsize=13, weight='bold'); fig.text(0.03, 0.925, f'Synthetic cross-hole test from INJ2.P4, {q0:.0f} mL/min for {dur / 3600:.1f} h · held-out realisation {SEED}, before stimulation\nfull 80 × 80 m section, outer edges at constant head · time runs on a log scale (accelerated)', fontsize=8.5, color='0.35', va='top')
MON = ['prp2p2', 'inj1p5', 'inj2p5', 'prp3p2', 'prp1p2', 'prp1p3', 'inj1p4', 'inj2p2', 'inj1p3', 'inj1p1']
cols = plt.get_cmap('tab10')(np.linspace(0, 1, 10)); lines = []
ap.plot(t, PR[:, 0], color='0.85', lw=1.0); lsrc, = ap.plot([], [], color='k', lw=2.2, label='INJ2.P4 (injection)')
for c_, k in zip(cols, MON):
    j = 1 + IV.index(k); ap.plot(t, np.where(PR[:, j] > 0.01, PR[:, j], np.nan), color='0.9', lw=0.8); l, = ap.plot([], [], color=c_, lw=1.3, label=k[:4].upper() + '.' + k[4:].upper()); lines.append((l, j))
ap.set_xscale('log'); ap.set_yscale('log'); ap.set_xlim(1, dur * 1.2); ap.set_ylim(0.01, max(PR.max() * 2, 10)); ap.set_ylabel('Δp (kPa)'); ap.set_xticklabels([])
ap.legend(fontsize=6.3, ncol=3, loc='lower right', frameon=False); ap.set_title('Pressure at the injection and monitoring intervals', fontsize=9, loc='left')
aq.plot(t, np.ones_like(t), color='k', lw=1.8, label='injection rate (constant)'); aq.plot(t, QO, color='0.88', lw=1.0); aq.plot(t, 1 - QO, color='0.88', lw=1.0)
lout, = aq.plot([], [], color='#257de0', lw=1.8, label='outflow through the boundary'); lsto, = aq.plot([], [], color='#f47230', lw=1.8, label='going into storage')
aq.set_xscale('log'); aq.set_xlim(1, dur * 1.2); aq.set_ylim(-0.05, 1.12); aq.set_xlabel('time since start of injection (s), log scale'); aq.set_ylabel('flow / injection rate')
aq.legend(fontsize=7, loc='center left', frameon=False); aq.set_title('Flow balance', fontsize=9, loc='left')
cur = [a.axvline(1, color='0.4', lw=0.8, ls='--') for a in (ap, aq)]
for a in (ap, aq):
    for sp in ('top', 'right'): a.spines[sp].set_visible(False)
def fmt(sec):
    return f'{sec:.0f} s' if sec < 60 else f'{sec / 60:.1f} min' if sec < 3600 else f'{sec / 3600:.1f} h'
def draw(i):
    v = P[i][~bh]; live.set_array(np.where(v > 0.1, v, np.nan))
    ttl.set_text(f't = {fmt(t[i])}   (Δp at source {PR[i, 0]:.1f} kPa)')
    lsrc.set_data(t[:i + 1], PR[:i + 1, 0])
    for l, j in lines: l.set_data(t[:i + 1], np.where(PR[:i + 1, j] > 0.01, PR[:i + 1, j], np.nan))
    lout.set_data(t[:i + 1], QO[:i + 1]); lsto.set_data(t[:i + 1], 1 - QO[:i + 1])
    for c_ in cur: c_.set_xdata([t[i], t[i]])
out = str(_ROOT / 'figures_out')
if MODE == 'frames':
    for i in (40, 150, 230, NF - 1): draw(i); fig.savefig(f'/tmp/anim_frame_{i}.png', dpi=dpi)
else:
    tmp = f'{out}/anim_inj2p4_seed{SEED}.tmp.mp4'
    wr = FFMpegWriter(fps=FPS, codec='libx264', extra_args=['-crf', '20', '-preset', 'veryfast', '-pix_fmt', 'yuv420p'])
    with wr.saving(fig, tmp, dpi=dpi):
        for i in list(range(NF)) + [NF - 1] * HOLD: draw(i); wr.grab_frame()
    os.replace(tmp, f'{out}/anim_inj2p4_seed{SEED}.mp4'); print('video done')
