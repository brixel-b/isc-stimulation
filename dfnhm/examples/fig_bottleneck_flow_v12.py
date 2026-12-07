"""v12 copy (7 Dec 2026) of fig_bottleneck_flow_v11.py. Check (6 Dec 2026, Bernard 09:01): does steady dipole flow between the illustrated pair follow the widest path and its bottleneck?
Same realisation/pair as fig_bottleneck_v12.py (selection rule there). Steady state, Q in at the first interval, out at the second (p = 0), cubic-law conductance T/L."""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
exec(open('fig_bottleneck_v12.py').read().split("fig = plt.figure")[0])
import scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.sparse.csgraph import connected_components
from matplotlib.colors import LogNorm
def flow(T):
    Tw = np.where(bh, T[~bh].max() + 2, T); C = 10 ** (Tw - T[~bh].max()) / np.maximum(net.seg_len, 0.05)   # scaled; open intervals 100x the most conductive fracture; length floor 5 cm for conditioning
    good = np.isfinite(C) & (C > 1e-16); print('  min/max C used', C[good].min(), C[good].max(), 'dropped', (~good).sum())
    _, lab = connected_components(coo_matrix((np.ones(good.sum()), (si[good], sj[good])), shape=(n, n)), directed=False); keep = np.where(lab == lab[a])[0]; assert lab[b] == lab[a]
    idx = -np.ones(n, int); idx[keep] = np.arange(len(keep)); e = good & (lab[si] == lab[a]); i_, j_, c_ = idx[si[e]], idx[sj[e]], C[e]
    A = sp.coo_matrix((np.r_[c_, c_, -c_, -c_], (np.r_[i_, j_, i_, j_], np.r_[i_, j_, j_, i_])), shape=(len(keep),) * 2).tocsr()
    f = np.zeros(len(keep)); f[idx[a]] = 1.0; free = np.ones(len(keep), bool); free[idx[b]] = False
    p = np.zeros(len(keep)); p[free] = sla.spsolve(A[free][:, free].tocsc(), f[free])
    P = np.zeros(n); P[keep] = p; q = np.where(e, C * (P[si] - P[sj]), 0.0)
    out = q[si == a].sum() - q[sj == a].sum(); res = np.abs(A[free][:, free] @ p[free] - f[free]).max(); print('  source outflow', round(out, 4), 'residual', res)
    return np.abs(q)     # fraction of the injected rate (Q = 1)
rows = []
c0 = 0.5 * (xy[a] + xy[b]); R = max(7.0, 0.5 * np.abs(xy[a] - xy[b]).max() + 5)
vis = ((np.abs(xy[si] - c0) < R).all(1) | (np.abs(xy[sj] - c0) < R).all(1)) & ~bh
fig, axs = plt.subplots(1, 2, figsize=(150/25.4, 78/25.4)); fig.subplots_adjust(left=0.02, right=0.88, top=0.88, bottom=0.12, wspace=0.05)
for axm, T, Pt, km, ttl in ((axs[0], T3, P3, k3, "before HS8 (after HS3)"), (axs[1], T8, P8, k8, "after HS8")):
    q = flow(T); f_bn = q[km]; f_path = np.median(q[Pt[~bh[Pt]]]) if (~bh[Pt]).any() else np.nan
    rows.append(dict(state=ttl, flux_through_bottleneck=f_bn, median_flux_on_path=f_path, max_flux_off_path=float(np.max(np.where(np.isin(np.arange(len(q)), Pt) | bh, 0, q)))))
    segs = np.stack([xy[si], xy[sj]], 1); v = vis & (q > 1e-4)
    lc = LineCollection(segs[v], array=q[v], cmap="viridis", norm=LogNorm(1e-3, 1), linewidths=0.4 + 2.0 * np.clip(np.log10(q[v]) + 3, 0, 3) / 3, zorder=2)
    axm.add_collection(LineCollection(segs[vis], colors="0.88", linewidths=0.3, zorder=1)); axm.add_collection(lc)
    axm.add_collection(LineCollection(segs[Pt], colors="#e8202a", linewidths=0.6, linestyles=(0, (2, 1.5)), zorder=3))
    mid = 0.5 * (xy[si[km]] + xy[sj[km]]); axm.scatter(*mid, marker="X", s=70, c="#ffb000", edgecolor="k", lw=0.7, zorder=5)
    for k, nm in ((a, pr[0]), (b, pr[1])): axm.scatter(*xy[k], s=18, c="k", zorder=6); axm.annotate(nm, xy[k], xytext=(4, 4), textcoords="offset points", fontsize=6)
    axm.set_title(f"{ttl}\n{100 * f_bn:.0f} % of the flow crosses the bottleneck", fontsize=6.5, pad=3)
    axm.set_xlim(c0[0] - R, c0[0] + R); axm.set_ylim(c0[1] - R, c0[1] + R); axm.set_aspect("equal"); axm.set_xticks([]); axm.set_yticks([])
    for s_ in axm.spines.values(): s_.set_color("#8a8a8a")
cax = fig.add_axes([0.9, 0.2, 0.015, 0.6]); cb = fig.colorbar(lc, cax=cax); cb.set_label("|flux| / injected rate (steady dipole)", fontsize=6); cb.ax.tick_params(labelsize=6)
from matplotlib.lines import Line2D as L
axs[1].legend([L([], [], c="#e8202a", lw=0.8, ls=(0, (2, 1.5))), L([], [], ls="", marker="X", mfc="#ffb000", mec="k", ms=7)], ["widest path", "bottleneck segment"], loc="lower right", fontsize=5.5, frameon=True, framealpha=0.9)
fig.text(0.02, 0.02, f"realisation {sd}, pair {pick.pair}; steady flow, Q in at {pr[0]}, out at {pr[1]}", fontsize=5.5, color="0.3")
for e_ in ("png", "pdf"): fig.savefig(f"/home/claude/audited/figures_out/v12_bottleneck_flow.{e_}", dpi=300)
print(pd.DataFrame(rows).round(3).to_string())
