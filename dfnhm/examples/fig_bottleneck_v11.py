"""v11 copy (7 Dec 2026) of fig_bottleneck_v10.py; same selection rule. Figure: pair bottleneck vs simulated pair diffusivity (rev 293-294) + DFN illustration of one HS8 pair (selection rule: realisation with the
median HS8 step of Δlog D among the HS8 pairs ending at inj1p5 with a step > 0.1)."""
import os, sys, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
sys.argv = ['x']; exec(open('perc_v9.py').read().split("if __name__")[0])
import json; CH = json.load(open(f'{OUT}/v11_choices.json')); CAL = CH['calibration']
os.environ.update(dict(BC='tunnel', TUN_BUF='1.5', M14_SHIFT=str(CAL['M14_SHIFT']), RATE_FAC=str(20 / CAL['H']), LINE=str(CAL['LINE']), LAM=str(CH['v11_lam']), OPEN_MODE='patch', DSCALE='1', HS1Z=''))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from scipy.stats import spearmanr
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order
import sitesec as SS, analyse_v7 as V; assert SS.BC == 'tunnel'
plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.8, "font.family": "DejaVu Sans"})
HSC = {"HS2": "tab:blue", "HS4": "tab:orange", "HS5": "tab:green", "HS3": "tab:purple", "HS8": "tab:red", "HS1": "tab:brown"}
D = pd.read_csv(f'{OUT}/v11_bottleneck_vs_D.csv'); E = D[D.dD.notna() & D.dB.notna()]
# --- pick the illustration (pre-stated rule)
O = SS.ORDER; H = D[(D.state == 'HS8') & D.pair.str.contains('inj1p5') & D.dD.notna()].merge(D[D.state == 'HS3'][['seed', 'pair', 'dD']].rename(columns={'dD': 'dD3'}), on=['seed', 'pair'])
H['step'] = H.dD - H.dD3; H = H[H.step > 0.1].sort_values('step').reset_index(drop=True); pick = H.iloc[len(H) // 2]; sd = int(pick.seed); pr = pick.pair.split('-')
print('pick', sd, pick.pair, round(pick.step, 2), 'of', len(H))
X = pickle.load(open(f'{OUT}/site_v11_test_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool); si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); xy = np.asarray(net.nodes)
def logT(bz):
    b, _ = SS.insitu(S, bz); return np.log10(b ** 3 / (12 * m.fluid.mu))
def widest(T, a, b):
    Tw = np.where(bh, T.max() + 5, T); w = (Tw.max() + 1.0) - Tw
    M = minimum_spanning_tree(coo_matrix((w, (si, sj)), shape=(n, n)).tocsr()); M = (M + M.T).tocsr()
    _, pred = breadth_first_order(M, a, directed=False, return_predecessors=True)
    eid = {(min(i, j), max(i, j)): k for k, (i, j) in enumerate(zip(si, sj))}; path = []; x = b
    while x != a: p = pred[x]; path.append(eid[(min(p, x), max(p, x))]); x = p
    path = np.array(path); kmin = path[np.argmin(Tw[path])]; return path, kmin
T3 = logT(SS.v8_apply(S, dl, 'real', upto='HS3')); T8 = logT(SS.v8_apply(S, dl, 'real', upto='HS8'))
a, b = int(net.wells[pr[0]]), int(net.wells[pr[1]]); P3, k3 = widest(T3, a, b); P8, k8 = widest(T8, a, b)
fig = plt.figure(figsize=(180/25.4, 72/25.4))
ax = fig.add_axes([0.075, 0.24, 0.235, 0.66]); m1 = fig.add_axes([0.37, 0.12, 0.29, 0.8]); m2 = fig.add_axes([0.69, 0.12, 0.29, 0.8])
ax.scatter(E.dB, E.dD, s=5, c="#1f5fc9", lw=0, alpha=0.35, rasterized=True)
r = spearmanr(E.dB, E.dD)[0]; w = [spearmanr(g.dB, g.dD)[0] for _, g in E.groupby('seed') if g.dB.nunique() > 1]
ax.text(0.03, 0.97, f"ρ = {r:+.2f} (pooled)\nρ = {np.nanmedian(w):+.2f} (median within realisation)\nn = {len(E)}; 24 realisations", transform=ax.transAxes, va="top", fontsize=5.8)
ax.axhline(0, c="0.8", lw=0.6, zorder=0); ax.axvline(0, c="0.8", lw=0.6, zorder=0)
ax.set_xlabel("Δlog bottleneck T of the pair\n(widest path, since pre-stimulation)"); ax.set_ylabel("Δlog D of the pair (simulated)")
for s in ax.spines.values(): s.set_color("#8a8a8a")
c0 = 0.5 * (xy[a] + xy[b]); R = max(7.0, 0.5 * np.abs(xy[a] - xy[b]).max() + 5)
vis = ((np.abs(xy[si] - c0) < R).all(1) | (np.abs(xy[sj] - c0) < R).all(1)) & ~bh
for axm, T, Pt, km, ttl in ((m1, T3, P3, k3, "before HS8 (after HS3)"), (m2, T8, P8, k8, "after HS8")):
    lv = np.clip((T - (-16)) / 6, 0, 1); segs = np.stack([xy[si], xy[sj]], 1)
    axm.add_collection(LineCollection(segs[vis], colors=plt.cm.Greys(0.12 + 0.75 * lv[vis] ** 2), linewidths=0.25 + 1.4 * lv[vis] ** 2, zorder=1))
    if T is T8:
        op = vis & (T8 - T3 > 0.1); axm.add_collection(LineCollection(segs[op], colors="tab:red", linewidths=1.6, alpha=0.8, zorder=2))
    axm.add_collection(LineCollection(segs[Pt], colors="#1f5fc9", linewidths=1.6, zorder=3))
    mid = 0.5 * (xy[si[km]] + xy[sj[km]]); axm.scatter(*mid, marker="X", s=70, c="#ffb000", edgecolor="k", lw=0.7, zorder=5)
    for k in SS.IVS:
        p = xy[net.wells[k]]; isp = k in pr; axm.scatter(*p, s=18 if isp else 8, c="#e8202a" if isp else "#777777", zorder=6, lw=0)
        if isp: axm.annotate(k, p, xytext=(4, 4), textcoords="offset points", fontsize=6, color="#e8202a")
    axm.set_title(f"{ttl}: bottleneck log T = {T[km]:.1f}", fontsize=6.5, pad=3)
    axm.set_xlim(c0[0] - R, c0[0] + R); axm.set_ylim(c0[1] - R, c0[1] + R); axm.set_aspect("equal"); axm.set_xticks([]); axm.set_yticks([])
    for s in axm.spines.values(): s.set_color("#8a8a8a")
from matplotlib.lines import Line2D as L
m2.legend([L([], [], c="#1f5fc9", lw=1.6), L([], [], ls="", marker="X", mfc="#ffb000", mec="k", mew=0.7, ms=7), L([], [], c="tab:red", lw=1.6, alpha=0.8), L([], [], c="0.4", lw=1.0)],
          ["widest path between the pair", "its bottleneck segment", "opened by HS8 (Δlog T > 0.1)", "fractures (darker = higher T)"], loc="lower right", fontsize=5.2, frameon=True, framealpha=0.9)
fig.text(0.37, 0.0, f"realisation {sd}, pair {pick.pair}; HS8 step Δlog D = {pick.step:+.2f}\n(median of {len(H)} HS8 pair steps > 0.1)", fontsize=5.5, color="0.3", va="bottom")
for a_, l in ((ax, "a."), (m1, "b."), (m2, "c.")): fig.text(a_.get_position().x0 - 0.04, 0.955, l, fontweight="bold", fontsize=9)
for e in ("png", "pdf"): fig.savefig(f"/home/claude/audited/figures_out/v11_bottleneck.{e}", dpi=300)
