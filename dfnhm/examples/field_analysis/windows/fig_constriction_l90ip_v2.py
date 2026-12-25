"""v2: panels fit inside the figure (v1 clipped the right column although the layout check passed), wider row gap, colour scale
-11 to -5, the value of the pre bottleneck printed next to the binding constriction (ties at the same log T can sit at different segments).
v1 notes follow.
L90 and invasion percolation for the two constriction cases of fig_constriction_v3, same zoom windows (25 Dec 2026, descriptive;
Bernard 20:01). Cases: network 27, INJ1-1 -> INJ1-2 (by-pass); network 87, INJ1-2 -> INJ1-3 (opening at the constriction).
Columns: L90 pre', L90 post (GK9o), invasion percolation pre', post.
- L90 (localind_v1 definition): dipole flow (source p0 + 10 kPa, observation p0, closed edge); the smallest set of live segments that carries
  90 % of sum l|q| (drawn dark); other segments with |q|/Q >= 1e-3 drawn light. L90 = its length / live length.
- Invasion percolation (PERC4 rule, here run until the observation interval is invaded): from the source interval, the segment with the
  highest log T adjacent to the invaded cluster is invaded next (packed borehole intervals infinitely conductive). Invaded segments coloured
  by log T; binding constriction = lowest log T accepted before the observation interval is reached (diamond); it equals the widest-path
  bottleneck (red circle = pre-stimulation bottleneck, as fig_constriction_v3).
Zoom windows computed exactly as in fig_constriction_v3 (from the dipole flow).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_constriction_l90ip_v1.py -> figures_out/paper/fig_constriction_l90ip_v1.png"""
import os, sys, json, heapq
import numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_constriction_l90ip_v2"); assert not os.path.exists(STEM + ".png")
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order
import isc_style as ST, p2n_core as C
from dfnhm.flow import solve, segment_flux
CASES = [(27, "inj1p1", "inj1p2", "By-pass: network 27, INJ1-1 → INJ1-2"), (87, "inj1p2", "inj1p3", "Opening at the constriction: network 87, INJ1-2 → INJ1-3")]
I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160)
CMAP = plt.get_cmap("cividis"); NORM = Normalize(-11, -5); L90C = "#2b4a8a"
def l90set(l, a):
    w = l * a; o = np.argsort(-w); c = np.cumsum(w[o]) / w.sum(); k = o[:np.searchsorted(c, 0.9) + 1]; return k
def invade(n, ptr, a_to, a_w, a_seg, s, t):
    inv = np.zeros(n, bool); inv[s] = True; h = [(-a_w[k], a_seg[k], a_to[k]) for k in range(ptr[s], ptr[s + 1])]; heapq.heapify(h); segs = []; Ts = []
    while h and not inv[t]:
        w, sg, u = heapq.heappop(h)
        if inv[u]: continue
        inv[u] = True; segs.append(sg); Ts.append(-w)
        for k in range(ptr[u], ptr[u + 1]):
            if not inv[a_to[k]]: heapq.heappush(h, (-a_w[k], a_seg[k], a_to[k]))
    return np.array(segs, int), np.array(Ts)
ST.apply(); W, H = 180, 120; fig = ST.figure(W, H); pw = 38.0; gp = 3.0; y1 = 68.0; y0 = 16.0; X0 = [8.0, 8 + pw + gp, 8 + 2 * (pw + gp) + 5, 8 + 3 * (pw + gp) + 5]
for row, (seed, s, o, title) in enumerate(CASES):
    M = C.Model(I, seed); net = M.fw.m.net; m = M.fw.m; X = np.asarray(net.nodes); si, sj, ln = net.seg_i, net.seg_j, net.seg_len; n = len(X)
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{seed}.npz")); bh = z["bh"].astype(bool); Ws, Wo = int(net.wells[s]), int(net.wells[o])
    o_ = np.argsort(np.r_[si, sj], kind="stable"); a_from = np.r_[si, sj][o_]; a_to = np.r_[sj, si][o_]; a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o_]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
    F = {}; TL = {}
    for st in ("pre", "GK9o"):
        b = z[f"b_{st}"]; T = b ** 3 / (12 * m.fluid.mu); p, out = solve(net, T, np.array([Ws, Wo]), np.array([m.p0 + 1e4, m.p0]))
        F[st] = np.abs(segment_flux(net, T, p)) / abs(out[Ws]); TL[st] = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu))
    w = np.where(bh, TL["pre"].max() + 5, TL["pre"]); cost = (w.max() + 1) - w
    key = np.minimum(si, sj).astype(np.int64) * n + np.maximum(si, sj); oo = np.lexsort((cost, key)); sel = oo[np.r_[True, key[oo][1:] != key[oo][:-1]]]
    Tr = minimum_spanning_tree(coo_matrix((cost[sel], (si[sel], sj[sel])), shape=(n, n)).tocsr()); Tr = Tr + Tr.T
    segof = {(min(a, b_), max(a, b_)): kk for kk, a, b_ in zip(sel, si[sel], sj[sel])}; _, pred = breadth_first_order(Tr, Ws, directed=False, return_predecessors=True)
    path = []; x = Wo
    while x != Ws: y = pred[x]; path.append(segof[(min(x, y), max(x, y))]); x = y
    kb = np.array(path)[np.argmin(w[np.array(path)])]
    show = (((F["pre"] >= 1e-2) if row == 0 else np.zeros_like(bh)) | (F["GK9o"] >= 1e-2)) & ~bh; P = np.r_[X[si[show]], X[sj[show]], X[[Ws, Wo]]]
    lo, hi = P.min(0), P.max(0); c = 0.5 * (lo + hi); half = max(0.5 * max(hi - lo) + 2.0, 4.0); xl, yl = (c[0] - half, c[0] + half), (c[1] - half, c[1] + half)
    inb = ~bh & (np.maximum(np.abs(X[si] - c).max(1), np.abs(X[sj] - c).max(1)) <= half * 1.05); SEG = np.stack([X[si], X[sj]], 1); mb = 0.5 * (X[si[kb]] + X[sj[kb]])
    for col in range(4):
        st = ("pre", "GK9o")[col % 2]; ax = ST.axes(fig, X0[col], y1 if row == 0 else y0, pw, pw); ax.set_aspect("equal"); ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_xticks([]); ax.set_yticks([])
        ax.add_collection(LineCollection(SEG[inb], colors="#e4e4e4", lw=0.35, zorder=1))
        if col < 2:
            f = F[st]; live = (f > 0) & ~bh; ks = np.flatnonzero(live)[l90set(ln[live], f[live])]; L90 = ln[ks].sum() / ln[live].sum()
            v = inb & (f >= 1e-3); ax.add_collection(LineCollection(SEG[v], colors="#b9c6df", lw=0.6, zorder=2))
            k9 = np.zeros(len(si), bool); k9[ks] = True; ax.add_collection(LineCollection(SEG[k9 & inb], colors=L90C, lw=1.6, zorder=4))
            txt = f"L90 {100 * L90:.2f} % of live length\n({ln[ks].sum():.0f} m)"
        else:
            wst = np.where(bh, TL[st].max() + 5, TL[st]); segs, Ts = invade(n, ptr, a_to, wst[a_seg], a_seg, Ws, Wo); notbh = ~bh[segs]
            vv = np.zeros(len(si), bool); vv[segs[notbh]] = True; vv &= inb; tl = TL[st][vv]; oo2 = np.argsort(tl)
            ax.add_collection(LineCollection(SEG[vv][oo2], colors=CMAP(NORM(tl[oo2])), lw=1.2, zorder=3))
            ib = segs[notbh][np.argmin(Ts[notbh])]; mi = 0.5 * (X[si[ib]] + X[sj[ib]]); ax.plot(*mi, marker="D", ms=4.5, mfc="white", mec=ST.INK, mew=0.9, zorder=8)
            txt = f"binding constriction log T {TL[st][ib]:.1f}\n(pre bottleneck segment {TL[st][kb]:.1f})\n{int(notbh.sum())} segments invaded ({ln[segs[notbh]].sum():.0f} m)"
        ax.plot(*mb, marker="o", ms=7, mfc="none", mec="#c0392b", mew=1.2, zorder=6)
        for wn, mk in ((Ws, "v"), (Wo, "o")): ax.plot(*X[wn], marker=mk, ms=4.5, mfc=ST.INK, mec="white", mew=0.6, zorder=7)
        ax.text(0.03, 0.03, txt, transform=ax.transAxes, fontsize=5.2, color=ST.INK, va="bottom", bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0))
        ax.set_title(["L90, pre", "L90, post", "invasion, pre", "invasion, post"][col], fontsize=6.4, pad=2); ST.letter(ax, "abcdefgh"[row * 4 + col], dx_mm=-1.0, dy_mm=1.5)
        if col == 0:
            ax.text(0.0, 1.17, title, transform=ax.transAxes, fontsize=6.8, fontweight="bold", color=ST.INK); sb = 5 if row == 0 else 1
            ax.plot([xl[0] + 0.06 * 2 * half, xl[0] + 0.06 * 2 * half + sb], [yl[1] - 0.07 * 2 * half] * 2, color=ST.INK, lw=1.2); ax.text(xl[0] + 0.06 * 2 * half + sb / 2, yl[1] - 0.055 * 2 * half, f"{sb} m", fontsize=5.6, ha="center", va="bottom")
cax = fig.add_axes([X0[3] / W, 8.5 / H, 36 / W, 1.6 / H]); cb = plt.colorbar(plt.cm.ScalarMappable(NORM, CMAP), cax=cax, orientation="horizontal"); cb.set_ticks([-11, -9, -7, -5])
cb.set_label("invaded segment log T (m²/s)", fontsize=5.8, labelpad=2.5); cb.ax.xaxis.set_label_position("top"); cb.ax.tick_params(labelsize=5.6, length=1.5)
fig.legend([plt.Line2D([], [], color=L90C, lw=1.6), plt.Line2D([], [], color="#b9c6df", lw=0.8), plt.Line2D([], [], marker="o", ls="", mfc="none", mec="#c0392b", mew=1.2, ms=7),
            plt.Line2D([], [], marker="D", ls="", mfc="white", mec=ST.INK, mew=0.9, ms=4.5)],
           ["segments carrying 90 % of flow", "other flowing segments", "pre-stimulation bottleneck", "binding constriction"], loc="center left", bbox_to_anchor=(6 / W, 9.5 / H), ncol=2, fontsize=5.6, frameon=False)
fig.text(8 / W, 1.5 / H, "Same windows as fig_constriction_v3. Flow and invasion enter through the packed borehole intervals (not drawn).", fontsize=5.4, color=ST.INK2)
ST.save(fig, STEM)
