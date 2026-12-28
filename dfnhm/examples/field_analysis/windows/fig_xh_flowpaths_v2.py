"""fig_xh_flowpaths_v2 (28 Dec 2026, DESCRIPTIVE; v1 panel titles of rows 2-3 overlapped the panels above): maps from out/xh_flowpaths_v1 (networks 27, 202, 194; pre' vs GK9o with the new gains).
For each source (INJ1-4, INJ1-1) one flow figure and one invasion figure:
 flow: columns before / after / change; |q|/Q per segment of the radial steady field (log colour, segments with |q|/Q < 1e-4 grey),
       change = log10(a_post / a_pre) where max(a) >= 1e-3; bridges (K9o) drawn black in the change column; title: d_Q, L90.
 invasion: invaded segments until the cluster reaches 25 m, coloured by invasion order; x = binding constriction; dashed circle 25 m.
View: 53 m square around (82, 92.5) as the flow-change maps. Boreholes dark grey, intervals white circles, source star.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_xh_flowpaths_v2.py [--dry]"""
import os, sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm, Normalize
from matplotlib.lines import Line2D as Ln
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
DRY = "--dry" in sys.argv; D = os.path.join(EX, "out", "xh_flowpaths_v1"); FIG = os.path.join(ROOT, "figures_out", "paper")
SEEDS = [27, 202, 194]; SRC = {"inj1p4": "INJ1-4 (S3.1)", "inj1p1": "INJ1-1 (S1.2)"}
C0 = np.array([82.0, 92.5]); HALF = 26.5; ext = (C0[0] - HALF, C0[0] + HALF, C0[1] - HALF, C0[1] + HALF)
ST.apply(); INK, GREY = "#222222", "#cfcfcf"
cmA = plt.cm.viridis; nA = LogNorm(1e-4, 1); cmD = plt.cm.RdBu_r; nD = TwoSlopeNorm(0, -2, 2); cmI = plt.cm.plasma
def base(ax, Z, seg_all):
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color("#888888"); s.set_linewidth(0.5)
    ax.add_collection(LineCollection(seg_all[Z["bh"]], colors="#555555", lw=0.9, zorder=3))
def wells(ax, Z, src):
    for w, k in Z["wells"]:
        p = Z["X"][int(k)][:2]
        if w == src: ax.plot(*p, marker="*", ms=7, mfc="#ffd400", mec="black", mew=0.5, zorder=6)
        else: ax.plot(*p, "o", ms=2.6, mfc="white", mec=INK, mew=0.5, zorder=5)
out = []
for src, slab in SRC.items():
    # ---------- flow figure
    fig = ST.figure(180, 202); W_, H_ = 50, 50; xs = [11, 66, 121]; ys = [138, 77, 16]
    for i, sd in enumerate(SEEDS):
        Z = np.load(os.path.join(D, f"s{sd}.npz"), allow_pickle=True); R = json.load(open(os.path.join(D, f"s{sd}.json"), encoding="utf-8"))["sources"][src]
        X = Z["X"]; seg = np.stack([X[Z["si"]][:, :2], X[Z["sj"]][:, :2]], 1); bh = Z["bh"]
        a0, a1 = Z[f"a_{src}_pre"], Z[f"a_{src}_post"]
        for j, (lab, a) in enumerate((("before", a0), ("after (GK9o)", a1))):
            ax = ST.axes(fig, xs[j], ys[i], W_, H_); base(ax, Z, seg); m = (a >= 1e-4) & ~bh
            ax.add_collection(LineCollection(seg[~m & ~bh], colors=GREY, lw=0.3, zorder=1))
            o = np.argsort(a[m]); ax.add_collection(LineCollection(seg[m][o], colors=cmA(nA(a[m][o])), lw=0.5 + 1.6 * nA(a[m][o]), zorder=2))
            wells(ax, Z, src); r = R["pre" if j == 0 else "post"]
            ax.set_title(f"network {sd}, {lab}\nd_Q {r['d_Q']:.3f}, L90 {r['L90']:.3f}", fontsize=5.8, color=INK, pad=2, linespacing=1.2)
        ax = ST.axes(fig, xs[2], ys[i], W_, H_); base(ax, Z, seg)
        m = (np.maximum(a0, a1) >= 1e-3) & ~bh; d = np.log10(np.maximum(a1, 1e-12) / np.maximum(a0, 1e-12)); d = np.clip(d, -2, 2)
        ax.add_collection(LineCollection(seg[~m & ~bh], colors=GREY, lw=0.3, zorder=1)); o = np.argsort(np.abs(d[m]))
        ax.add_collection(LineCollection(seg[m][o], colors=cmD(nD(d[m][o])), lw=0.6 + 0.6 * np.abs(d[m][o]), zorder=2))
        ax.add_collection(LineCollection(seg[Z["bridged"]], colors="black", lw=1.6, zorder=4)); wells(ax, Z, src)
        c = R["change"]; ax.set_title(f"change log(a_after / a_before)\nbackbone Jaccard {c['jaccard_backbone']:.2f}, flow overlap {c['flow_overlap']:.2f}", fontsize=5.8, color=INK, pad=2, linespacing=1.2)
    cb = fig.colorbar(plt.cm.ScalarMappable(nA, cmA), cax=ST.axes(fig, 30, 7.0, 70, 1.8), orientation="horizontal", extend="min"); cb.set_label("flow share |q|/Q (radial steady field)", fontsize=5.8); cb.ax.tick_params(labelsize=5)
    cb = fig.colorbar(plt.cm.ScalarMappable(nD, cmD), cax=ST.axes(fig, 121, 7.0, 50, 1.8), orientation="horizontal", extend="both"); cb.set_label("log₁₀ change; black = K9o bridges", fontsize=5.8); cb.ax.tick_params(labelsize=5)
    fig.text(0.5, 0.995, f"Source {slab}: steady flow paths before and after", ha="center", va="top", fontsize=7, color=INK)
    prob = ST.check(fig); print(src, "flow layout problems:", prob); stem = os.path.join(FIG, f"fig_xh_flow_{src}_v2")
    if not DRY and not prob: assert not os.path.exists(stem + ".png"); fig.savefig(stem + ".png", dpi=300); out.append(stem)
    plt.close(fig)
    # ---------- invasion figure
    fig = ST.figure(120, 202); xs2 = [10, 66]
    for i, sd in enumerate(SEEDS):
        Z = np.load(os.path.join(D, f"s{sd}.npz"), allow_pickle=True); R = json.load(open(os.path.join(D, f"s{sd}.json"), encoding="utf-8"))["sources"][src]
        X = Z["X"]; seg = np.stack([X[Z["si"]][:, :2], X[Z["sj"]][:, :2]], 1); bh = Z["bh"]; s0 = X[int(dict(Z["wells"])[src])][:2]
        for j, st in enumerate(("pre", "post")):
            ax = ST.axes(fig, xs2[j], ys[i], W_, H_); base(ax, Z, seg); ax.add_collection(LineCollection(seg[~bh], colors=GREY, lw=0.25, zorder=1))
            sq = Z[f"inv_{src}_{st}"].astype(int); k = np.arange(len(sq)); nI = Normalize(0, max(len(sq) - 1, 1))
            ax.add_collection(LineCollection(seg[sq], colors=cmI(nI(k)), lw=1.0, zorder=2))
            r = R[st]; e = r["inv_binding_seg"]; pm = seg[e].mean(0); ax.plot(*pm, "x", ms=6, mew=1.3, c="black", zorder=7)
            ax.add_patch(plt.Circle(s0, 25, fill=False, ls="--", lw=0.6, ec="#555555", zorder=2)); wells(ax, Z, src)
            ax.set_title(f"network {sd}, {'before' if st == 'pre' else 'after (GK9o)'}\nbinding log T {r['inv_binding_logT']:.2f} at r {r['inv_binding_r']:.1f} m ({r['inv_binding_zone']})", fontsize=5.8, color=INK, pad=2, linespacing=1.2)
    cb = fig.colorbar(plt.cm.ScalarMappable(Normalize(0, 1), cmI), cax=ST.axes(fig, 25, 7.0, 70, 1.8), orientation="horizontal"); cb.set_ticks([0, 1]); cb.set_ticklabels(["first", "last invaded (25 m)"]); cb.ax.tick_params(labelsize=5)
    fig.text(0.5, 0.995, f"Source {slab}: invasion percolation to 25 m", ha="center", va="top", fontsize=7, color=INK)
    prob = ST.check(fig); print(src, "invasion layout problems:", prob); stem = os.path.join(FIG, f"fig_xh_invasion_{src}_v2")
    if not DRY and not prob: assert not os.path.exists(stem + ".png"); fig.savefig(stem + ".png", dpi=300); out.append(stem)
    plt.close(fig)
print("saved", out)
