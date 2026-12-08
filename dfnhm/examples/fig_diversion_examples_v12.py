"""Illustration (display only): flow routes before/after stimulation for two pairs of one v12 realisation:
a 'winner' (diffusivity up, connectivity ratio up) and a 'left-behind' pair (diffusivity down, apparent S up, connectivity ratio flat).
Steady injection Q at the source, drained tunnels (model BC). Colour = |flux|/Q; white dashed = minimum diffusive time-of-flight path to the observer;
X = bottleneck segment of the widest path. Third column: change in log |flux| (red = more flow).
  python fig_diversion_examples_v12.py SEED SRC_WIN OBS_WIN SRC_LB OBS_LB [STATE]"""
import os, sys, json, pickle, numpy as np, warnings; warnings.filterwarnings("ignore")
ARGV = sys.argv[1:]; sys.argv = ['x']; exec(open('perc_v9.py').read().split("if __name__")[0])
os.environ.update(DPATH_UM=str(json.load(open(f'{OUT}/v12_choices.json'))['dpath_um']), CTRL='0')
import sitesec_v12, sitesec as SS, analyse_v7 as V
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.sparse.csgraph import dijkstra, minimum_spanning_tree, breadth_first_order
sd = int(ARGV[0]); P1, P2 = (ARGV[1], ARGV[2]), (ARGV[3], ARGV[4]); ST = ARGV[5] if len(ARGV) > 5 else 'HS1'
X = pickle.load(open(f'{OUT}/site_v12_test_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
S = SS.setup(sd); m = S['model']; net = m.net; si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); bh = np.asarray(S['bh'], bool)
L = np.maximum(np.asarray(net.seg_len), 1e-6); dr = np.asarray(S['drained']); free = np.setdiff1d(np.arange(n), dr); pos = -np.ones(n, int); pos[free] = np.arange(len(free))
seg_of = {}
def props(bz):
    b, st = SS.insitu(S, bz); T = b ** 3 / (12 * m.fluid.mu); return T, st
def flow(T, a):
    C = T / L; A = coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr()[free][:, free].tocsc()
    dg = A.diagonal(); A = A + coo_matrix((np.full(len(free), 1e-9 * np.median(dg[dg > 0])), (np.arange(len(free)), np.arange(len(free)))), shape=A.shape).tocsc()
    r = np.zeros(len(free)); r[pos[a]] = 1.0; x = np.zeros(n); x[free] = splu(A).solve(r); return x, C * np.abs(x[si] - x[sj])
def path_segments(pred, a, c, val):
    best = {}
    for k in range(len(si)):
        key = (min(si[k], sj[k]), max(si[k], sj[k]))
        if key not in best or val[k] > val[best[key]]: best[key] = k
    out, x = [], c
    while x != a and x >= 0: p = pred[x]; out.append(best[(min(p, x), max(p, x))]); x = p
    return out
def analyse(T, st, a, c):
    x, q = flow(T, a); kap = x[c] / x[a]
    W = coo_matrix((L / np.sqrt(T / np.maximum(st, 1e-300)), (si, sj)), shape=(n, n)).tocsr(); d, pred = dijkstra(W, directed=False, indices=a, return_predecessors=True)
    tt = path_segments(pred, a, c, -L / np.sqrt(T / np.maximum(st, 1e-300)))
    lT = np.log10(T); lTb = np.where(bh, lT.max() + 5, lT); w = (lTb.max() + 1) - lTb
    M = minimum_spanning_tree(coo_matrix((w, (si, sj)), shape=(n, n)).tocsr()); M = (M + M.T).tocsr(); _, pr = breadth_first_order(M, a, directed=False, return_predecessors=True)
    wp = path_segments(pr, a, c, lTb); bn = wp[int(np.argmin(lTb[wp]))] if wp else None
    return q, kap, tt, bn, np.log10(d[c])
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm
T0, s0 = props(S['bz']); T1, s1 = props(SS.v8_apply(S, dl, 'real', upto=ST)); opened = (np.log10(T1) - np.log10(T0)) > 0.1
segs = np.stack([net.nodes[si], net.nodes[sj]], 1); NM = lambda k: k[:4].upper() + '.' + k[4:].upper()
ks = list(V.K); A1 = V.arr({sd: X}, [sd], ST, 1)[0]; A2 = V.arr({sd: X}, [sd], ST, 2)[0]
fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.3)); fig.subplots_adjust(left=0.04, right=0.9, top=0.88, bottom=0.04, wspace=0.06, hspace=0.32)
for r, (pa, pb) in enumerate((P1, P2)):
    a, c = int(net.wells[pa]), int(net.wells[pb]); j = ks.index((pa, pb))
    q0, k0, tt0, bn0, lt0 = analyse(T0, s0, a, c); q1, k1, tt1, bn1, lt1 = analyse(T1, s1, a, c)
    P = np.r_[net.nodes[a], net.nodes[c]].reshape(2, 2); cx, cy = P.mean(0); half = max(14, 0.75 * np.ptp(P, 0).max() + 6)
    for col, (q, tt, bn, ttl) in enumerate(((q0, tt0, bn0, f'pre:  $\\kappa$ = {k0:.2f}'), (q1, tt1, bn1, f'after {ST}:  $\\kappa$ = {k1:.2f}'))):
        A_ = ax[r, col]; A_.add_collection(LineCollection(segs[~bh], colors='0.88', linewidths=0.3))
        o = np.argsort(q); v = np.clip(q[o], 1e-4, 1); lc = LineCollection(segs[o], array=v, cmap='viridis', norm=LogNorm(1e-4, 1), linewidths=0.3 + 2.2 * (np.log10(v) + 4) / 4); A_.add_collection(lc)
        if col == 1: A_.add_collection(LineCollection(segs[opened & ~bh], colors='#d62728', linewidths=0.6, alpha=0.35))
        A_.add_collection(LineCollection(segs[tt], colors='w', linewidths=1.1, linestyles='--'))
        if bn is not None: A_.plot(*segs[bn].mean(0), 'X', ms=8, mfc='orange', mec='k', mew=0.8, zorder=6)
        A_.plot(*net.nodes[a], 'o', ms=6, mfc='#d62728', mec='k', zorder=7); A_.plot(*net.nodes[c], 's', ms=6, mfc='w', mec='k', zorder=7)
        A_.annotate(NM(pa), net.nodes[a], xytext=(5, 4), textcoords='offset points', fontsize=6, fontweight='bold'); A_.annotate(NM(pb), net.nodes[c], xytext=(5, -9), textcoords='offset points', fontsize=6, fontweight='bold')
        A_.set_xlim(cx - half, cx + half); A_.set_ylim(cy - half, cy + half); A_.set_aspect('equal'); A_.set_xticks([]); A_.set_yticks([]); A_.set_title(ttl, fontsize=7)
    A_ = ax[r, 2]; dq = np.log10(np.clip(q1, 1e-6, None)) - np.log10(np.clip(q0, 1e-6, None)); sel = (np.maximum(q0, q1) > 1e-3); o = np.argsort(np.abs(dq[sel]))
    A_.add_collection(LineCollection(segs[~bh], colors='0.9', linewidths=0.3))
    lcd = LineCollection(segs[sel][o], array=dq[sel][o], cmap='RdBu_r', norm=TwoSlopeNorm(0, -1.5, 1.5), linewidths=1.2); A_.add_collection(lcd)
    A_.plot(*net.nodes[a], 'o', ms=6, mfc='#d62728', mec='k', zorder=7); A_.plot(*net.nodes[c], 's', ms=6, mfc='w', mec='k', zorder=7)
    A_.set_xlim(cx - half, cx + half); A_.set_ylim(cy - half, cy + half); A_.set_aspect('equal'); A_.set_xticks([]); A_.set_yticks([]); A_.set_title('change in flow (log |flux|)', fontsize=7)
    kind = 'winner: strengthened route' if r == 0 else 'left behind: flow diverted elsewhere'
    fig.text(0.04, [0.935, 0.465][r], f'{"ab"[r]}  {NM(pa)} $\\rightarrow$ {NM(pb)} ({kind}):  $\\Delta$log D = {A1[j]:+.2f},  $\\Delta$log S$_{{app}}$ = {A2[j]:+.2f},  '
             f'$\\Delta$log $\\kappa$ = {np.log10(k1 / k0):+.2f},  $\\Delta$log $\\tau$ = {lt1 - lt0:+.2f}', fontsize=7, fontweight='bold')
cb = fig.colorbar(lc, cax=fig.add_axes([0.915, 0.55, 0.012, 0.3])); cb.set_label('|flux| / Q', fontsize=6); cb.ax.tick_params(labelsize=5)
cb2 = fig.colorbar(lcd, cax=fig.add_axes([0.915, 0.08, 0.012, 0.3])); cb2.set_label('$\\Delta$log |flux|', fontsize=6); cb2.ax.tick_params(labelsize=5)
fig.text(0.5, -0.01, f'v12 realisation {sd}; steady injection at the source (red dot), drained tunnels; white dashed: fastest diffusive path to the observer (square);\n'
         f'orange X: bottleneck of the widest path; faint red: fractures opened by the stimulations up to {ST}. Display only.', fontsize=5, ha='center')
stem = f'figures_out/diversion_examples_v12_r{sd}'; k = 1
while os.path.exists(stem + '.png'): stem = f'figures_out/diversion_examples_v12_r{sd}_{k}'; k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=300, bbox_inches='tight')
print(stem)
