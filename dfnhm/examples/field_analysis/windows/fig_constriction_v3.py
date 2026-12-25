"""v3 = v2 + note that the borehole intervals (through which flow enters and leaves) are not drawn. v2: bridges drawn above the flow (were hidden under it), row 2 zoomed on the post flow (pre flow takes long detours out of the
window, noted in the panel), panel letters aligned, colourbar label spacing. v1 notes follow.
Impact of constrictions on the flow between interval pairs (25 Dec 2026, descriptive; Bernard 19:55 'figures, maybe zoomed in, that show
the impact of constrictions'). Illustrates localind_v1 (localind_prereg.md).
Rows: (1) by-pass, network 27, INJ1-1 -> INJ1-2: the pre-stimulation bottleneck carries 93 % of the dipole flow pre and 1 % post, because a
bridge opens a route around it; (2) opening through the constriction, network 87, INJ1-2 -> INJ1-3: the pre bottleneck (at the background
floor) carries ~1 % pre and 99 % post, because the bridge is placed at it. Columns: pre' and post (GK9o) dipole flow, zoomed on the flowing
part; segment colour and width = log10(|q| / Q) (only >= 1e-3 drawn). Right: all model pairs of the 9 field-like networks (localind_v1).
Dipole: source at p0 + 10 kPa, observation interval at p0, closed edge (as localind_v1). Bridges = segments whose aperture differs between
pre' and K9o.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_constriction_v1.py -> figures_out/paper/fig_constriction_v1.png"""
import os, sys, json, glob
import numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_constriction_v3"); assert not os.path.exists(STEM + ".png")
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
import isc_style as ST, p2n_core as C
from dfnhm.flow import solve, segment_flux
LAB = lambda s: s.upper().replace("P", "-") if s.startswith("inj") else s.upper().replace("P", "-")
CASES = [(27, "inj1p1", "inj1p2", "By-pass: network 27, INJ1-1 → INJ1-2"), (87, "inj1p2", "inj1p3", "Opening at the constriction: network 87, INJ1-2 → INJ1-3")]
I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160)
CMAP = plt.get_cmap("viridis_r"); NORM = Normalize(-3, 0)
ST.apply(); W, H = 180, 142; fig = ST.figure(W, H); mw = 50.0; hh = 50.0; y1 = 80.0; y0 = 14.0; xs = [12.0, 66.0]
for row, (seed, s, o, title) in enumerate(CASES):
    M = C.Model(I, seed); net = M.fw.m.net; m = M.fw.m; X = np.asarray(net.nodes); si, sj = net.seg_i, net.seg_j
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{seed}.npz")); bh = z["bh"].astype(bool)
    d = json.load(open(os.path.join(EX, "out", "localind_v1", f"r{seed}.json")))["states"]; k = f"{s}>{o}"
    bridge = (np.abs(z["b_K9o"] - z["b_pre"]) > 1e-12) & ~bh; Ws, Wo = int(net.wells[s]), int(net.wells[o])
    F = {}
    for st in ("pre", "GK9o"):
        b = z[f"b_{st}"]; T = b ** 3 / (12 * m.fluid.mu); p, out = solve(net, T, np.array([Ws, Wo]), np.array([m.p0 + 1e4, m.p0]))
        q = np.abs(segment_flux(net, T, p)); Q = abs(out[Ws]); F[st] = q / Q
    # pre bottleneck segment: recompute as in localind_v1 via the stored share? locate it as the segment on the pre widest path with min T
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import minimum_spanning_tree, breadth_first_order
    Tl = np.log10(m.fluid.rho_g * z["b_pre"] ** 3 / (12 * m.fluid.mu)); w = np.where(bh, Tl.max() + 5, Tl); cost = (w.max() + 1) - w; n = len(X)
    key = np.minimum(si, sj).astype(np.int64) * n + np.maximum(si, sj); o_ = np.lexsort((cost, key)); sel = o_[np.r_[True, key[o_][1:] != key[o_][:-1]]]
    Tr = minimum_spanning_tree(coo_matrix((cost[sel], (si[sel], sj[sel])), shape=(n, n)).tocsr()); Tr = Tr + Tr.T
    segof = {(min(a, b_), max(a, b_)): kk for kk, a, b_ in zip(sel, si[sel], sj[sel])}; _, pred = breadth_first_order(Tr, Ws, directed=False, return_predecessors=True)
    path = []; x = Wo
    while x != Ws: y = pred[x]; path.append(segof[(min(x, y), max(x, y))]); x = y
    path = np.array(path); kb = path[np.argmin(w[path])]
    assert abs(F["pre"][kb] - d["pre"]["dipole"][k]["s_b_pre"]) < 1e-6, (F["pre"][kb], d["pre"]["dipole"][k]["s_b_pre"])
    show = (((F["pre"] >= 1e-2) if row == 0 else np.zeros_like(bh)) | (F["GK9o"] >= 1e-2)) & ~bh; P = np.r_[X[si[show]], X[sj[show]], X[[Ws, Wo]]]
    lo, hi = P.min(0), P.max(0); c = 0.5 * (lo + hi); half = max(0.5 * max(hi - lo) + 2.0, 4.0); xl, yl = (c[0] - half, c[0] + half), (c[1] - half, c[1] + half)
    for col, st in enumerate(("pre", "GK9o")):
        ax = ST.axes(fig, xs[col], y1 if row == 0 else y0, mw, hh); ax.set_aspect("equal"); ax.set_xlim(*xl); ax.set_ylim(*yl)
        inb = ~bh & (np.maximum(np.abs(X[si] - c).max(1), np.abs(X[sj] - c).max(1)) <= half * 1.05)
        SEG = np.stack([X[si], X[sj]], 1); ax.add_collection(LineCollection(SEG[inb], colors="#e4e4e4", lw=0.35, zorder=1))
        if st == "GK9o": ax.add_collection(LineCollection(SEG[bridge & inb], colors="#e66101", lw=3.2, alpha=0.75, zorder=5))
        f = F[st]; v = inb & (f >= 1e-3); lf = np.log10(f[v]); oo = np.argsort(lf)
        ax.add_collection(LineCollection(SEG[v][oo], colors=CMAP(NORM(lf[oo])), lw=0.5 + 1.6 * NORM(lf[oo]).clip(0, 1), zorder=3))
        mb = 0.5 * (X[si[kb]] + X[sj[kb]]); ax.plot(*mb, marker="o", ms=7, mfc="none", mec="#c0392b", mew=1.2, zorder=6)
        for wn, mk in ((Ws, "v"), (Wo, "o")): ax.plot(*X[wn], marker=mk, ms=4.5, mfc=ST.INK, mec="white", mew=0.6, zorder=7)
        ax.set_xticks([]); ax.set_yticks([])
        sb = F[st][kb]; dq = d[st]["dipole"][k]["d_Q"]; lc = d[st]["dipole"][k]["logC"]
        ax.text(0.03, 0.03, f"flow through bottleneck {100 * sb:.0f} %\nd_Q {dq:.4f}   log C {lc:.2f}", transform=ax.transAxes, fontsize=5.6, color=ST.INK, va="bottom",
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0))
        ax.set_title(("pre-stimulation" if st == "pre" else "post (local opening + bridges)"), fontsize=6.4, pad=2)
        ST.letter(ax, ("ab" if row == 0 else "de")[col], dx_mm=-1.0, dy_mm=1.5)
        if col == 0: ax.text(0.0, 1.17, title, transform=ax.transAxes, fontsize=6.8, fontweight="bold", color=ST.INK)
        if row == 1 and st == "pre": ax.text(0.97, 0.97, "most pre-stimulation flow\nleaves this window (long detour)", transform=ax.transAxes, fontsize=5.4, color=ST.INK2, ha="right", va="top", bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0))
        if col == 0: ax.plot([xl[0] + 0.06 * 2 * half, xl[0] + 0.06 * 2 * half + (5 if row == 0 else 1)], [yl[1] - 0.07 * 2 * half] * 2, color=ST.INK, lw=1.2); ax.text(xl[0] + 0.06 * 2 * half + (2.5 if row == 0 else 0.5), yl[1] - 0.055 * 2 * half, ("5 m" if row == 0 else "1 m"), fontsize=5.6, ha="center", va="bottom")
# summary panels from localind_v1 (all pairs, 9 networks)
A = []; B = []
for f in sorted(glob.glob(os.path.join(EX, "out", "localind_v1", "r*.json"))):
    dd = json.load(open(f))["states"]; a, b = dd["pre"]["dipole"], dd["GK9o"]["dipole"]
    for k in a:
        if None in (a[k]["d_Q"], b[k]["d_Q"], a[k]["s_b_pre"], b[k]["s_b_pre"]) or not np.isfinite(a[k]["logT_b"]): continue
        A.append((b[k]["logT_b"] - a[k]["logT_b"], 100 * (b[k]["d_Q"] - a[k]["d_Q"]) / a[k]["d_Q"])); B.append((a[k]["s_b_pre"], b[k]["s_b_pre"]))
A, B = np.array(A), np.array(B)
ac = ST.axes(fig, 132, y1 + 4, 42, 42); ac.scatter(A[:, 0], A[:, 1], s=4, color="#4C72B0", alpha=0.35, lw=0, zorder=3); ac.axhline(0, color=ST.INK2, lw=0.5); ac.axvline(0, color=ST.INK2, lw=0.5)
ac.set_xlabel("bottleneck opening Δlog T_b"); ac.set_ylabel("change in dipole d_Q (%)"); ac.set_ylim(-100, 40); ST.letter(ac, "c", dx_mm=-11, dy_mm=1.5)
ac.set_title("all pairs, 9 networks", fontsize=6.4, pad=2)
af = ST.axes(fig, 132, y0 + 4, 42, 42); af.scatter(B[:, 0], B[:, 1], s=4, color="#4C72B0", alpha=0.35, lw=0, zorder=3); af.plot([0, 1], [0, 1], color=ST.INK2, lw=0.6, ls=(0, (3, 2)))
af.set_xlim(0, 1); af.set_ylim(0, 1); af.set_xlabel("share through pre bottleneck, pre"); af.set_ylabel("same segment, post"); ST.letter(af, "f", dx_mm=-11, dy_mm=1.5)
af.text(0.97, 0.06, "by-pass", fontsize=5.6, ha="right", color=ST.INK2); af.text(0.05, 0.92, "opening at\nthe constriction", fontsize=5.6, color=ST.INK2, va="top")
cax = fig.add_axes([xs[0] / W, 6.0 / H, 40 / W, 1.6 / H]); cb = plt.colorbar(plt.cm.ScalarMappable(NORM, CMAP), cax=cax, orientation="horizontal"); cb.set_ticks([-3, -2, -1, 0])
cb.set_label("dipole flow share log10(|q| / Q)", fontsize=5.8, labelpad=2.5); cb.ax.xaxis.set_label_position("top"); cb.ax.tick_params(labelsize=5.6, length=1.5)
fig.legend([plt.Line2D([], [], marker="v", ls="", mfc=ST.INK, mec="white", ms=5), plt.Line2D([], [], marker="o", ls="", mfc=ST.INK, mec="white", ms=5),
            plt.Line2D([], [], marker="o", ls="", mfc="none", mec="#c0392b", mew=1.2, ms=7), plt.Line2D([], [], color="#e66101", lw=2.6, alpha=0.45)],
           ["source interval", "observation interval", "pre-stimulation bottleneck", "bridge"], loc="center left", bbox_to_anchor=(62 / W, 7.5 / H), ncol=4, fontsize=5.6, frameon=False)
fig.text(66 / W, 1.5 / H, "Flow enters and leaves through the packed borehole intervals (not drawn).", fontsize=5.4, color=ST.INK2)
ST.save(fig, STEM)
