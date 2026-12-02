"""Figure: the four statistical background networks (+ baseline) - example maps and results vs percolation parameter."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import importlib
BLK, BLU, GRY, INK, INK2 = '#1a1a1a', '#257de0', '0.6', '#222222', '#6b6b6b'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2, 'axes.labelcolor': INK, 'legend.frameon': False})
V = [('Sparse', '_v6_sparse', dict(BG_P21='0.4'), 1.8), ('Short fractures', '_v6_short', dict(BG_ALPHA='3.0'), 2.3), ('Baseline', '_v6', {}, 5.8),
     ('Long fractures', '_v6_long', dict(BG_ALPHA='2.0'), 6.9), ('Dense', '_v6_dense', dict(BG_P21='1.2'), 8.2)]
os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', ALPHA='1e5', BG='1e3', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', LINE='1', SEG_RULES='1', OPEN_MODE='events', OMP_NUM_THREADS='1')
maps = []
for nm, tag, env, p in V:
    os.environ['BG_P21'] = ''; os.environ['BG_ALPHA'] = ''; os.environ.update(env)
    import sitesec as Z; importlib.reload(Z); S = Z.setup(3); net = S['model'].net
    seg = np.stack([net.nodes[net.seg_i], net.nodes[net.seg_j]], 1)
    maps.append((seg, S['core'], S['fz'] & ~S['core'], S['bh'], {k: Z.IVSEG[k] for k in Z.IVSEG}))
import analyse_v4 as A
fig = plt.figure(figsize=(7.2, 5.6)); gt = fig.add_gridspec(1, 5, top=0.95, bottom=0.62, left=0.06, right=0.98, wspace=0.1); gb = fig.add_gridspec(1, 3, top=0.47, bottom=0.1, left=0.08, right=0.98, wspace=0.55)
for j, ((nm, tag, env, p), (seg, core, dz, bh, ivs)) in enumerate(zip(V, maps)):
    a = fig.add_subplot(gt[0, j]); bg = ~core & ~dz & ~bh
    a.add_collection(LineCollection(seg[bg], colors='0.55', linewidths=0.25)); a.add_collection(LineCollection(seg[dz], colors='#e8a06a', linewidths=0.35))
    a.add_collection(LineCollection(seg[core], colors=BLK, linewidths=0.9))
    for k, (u, w) in ivs.items(): a.plot([u[0], w[0]], [u[1], w[1]], color=BLU, lw=1.4)
    a.set_xlim(0, 80); a.set_ylim(0, 80); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    a.set_title(f'{nm}\np = {p}', fontsize=7.5, color=INK)
    if j == 0: a.plot([5, 25], [-5, -5], color=BLK, lw=1.5, clip_on=False); a.text(15, -10, '20 m', ha='center', va='top', fontsize=6.5, clip_on=False)
fig.text(0.02, 0.97, 'a.', fontweight='bold', fontsize=9)
seeds = list(range(3, 19)); rows = []
for nm, tag, env, p in V:
    E, R = A.load(tag, 'events'), A.load(tag, 'events_rot'); s = [x for x in seeds if x in E and x in R]
    rows.append((nm, p, np.nanmean(A.arr(E, s, 'HS1', 1), 1), np.nanmean(A.arr(R, s, 'HS1', 1), 1), np.array([A.slope(E, x) for x in s]), np.nanmean(A.arr(E, s, 'HS1', 2), 1)))
xs = np.arange(len(V)); short = ['sparse', 'short', 'base', 'long', 'dense']
def box(ax, data, pos, col):
    d = data[np.isfinite(data)]; ax.boxplot(d, positions=[pos], widths=0.32, patch_artist=True, showfliers=False, boxprops=dict(facecolor=col, color=col, alpha=0.85), medianprops=dict(color=BLK), whiskerprops=dict(color=col), capprops=dict(color=col))
b = fig.add_subplot(gb[0, 0]); c = fig.add_subplot(gb[0, 1]); d = fig.add_subplot(gb[0, 2])
for i, (nm, p, re, ro, sl, ds) in enumerate(rows):
    box(b, re, i - 0.18, BLU); box(b, ro, i + 0.18, GRY); box(c, sl, i, BLU); box(d, ds, i, BLU)
b.axhline(A.fD.mean(), color=BLK, ls='--', lw=0.8); b.axhline(0, color='0.85', lw=0.6); b.set_ylabel('Δlog D on field links')
b.plot([], [], 's', color=BLU, label='catalogue events'); b.plot([], [], 's', color=GRY, label='rotated (null)'); b.legend(fontsize=6, loc='upper left')
c.axhspan(-0.58, -0.19, color='0.9', lw=0); c.axhline(-0.38, color=BLK, ls='--', lw=0.8); c.axhline(0, color='0.85', lw=0.6); c.set_ylabel('slope, log(D/D₀) vs log D₀')
d.axhline(-0.16, color=BLK, ls='--', lw=0.8); d.axhline(0, color='0.85', lw=0.6); d.set_ylabel('Δlog S_app')
for q, t in ((b, 'b.'), (c, 'c.'), (d, 'd.')):
    q.set_xticks(xs); q.set_xticklabels([f'{s_}\n{r[1]}' for s_, r in zip(short, rows)], fontsize=6.5); q.set_xlabel('network (percolation p)', fontsize=7)
    for s_ in ('top', 'right'): q.spines[s_].set_visible(False)
    q.text(-0.35, 1.03, t, transform=q.transAxes, fontweight='bold', fontsize=9)
for e in ('png', 'pdf'): fig.savefig(str(_ROOT / "figures_out") + f'/dfn_network_variants.{e}', dpi=300, bbox_inches='tight')
print('ok')
