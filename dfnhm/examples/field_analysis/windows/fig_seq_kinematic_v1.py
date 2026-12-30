"""fig_seq_kinematic_v1 (30 Dec 2026, DESCRIPTIVE; Bernard 15:20 "yes"): step-by-step kinematic reconstruction of the v16u9 reference,
one figure per best network (27, 218, 199). Columns: the stimulations in field order (HS2, HS4, HS5, HS3, HS8, HS1); the last column of
row 4 is the field. Rows:
 1. what changed so far: local opening (log10 aperture rise > 0.1 against pre', bridges excluded), bridges of earlier steps (grey) and
    of this step (black), stimulated interval (star) (out/scen_gk9_v29_seq);
 2. radial steady flow share |q|/Q from the stimulated interval after the step (out/seq_flowpaths_v3, scaled and refined solve, QC
    gated at 1e-8); text: Q after / Q before the step;
 3. widest paths from the stimulated interval to every packed interval after the step, bottleneck of each path (x); text: median rise of
    the bottleneck log T over the intervals during this step;
 4. model cross-hole pressure responses of the field pairs (out/onset/pairs.csv) whose onset is earlier than before stimulation by more
    than 0.1 log10 units after the step (line from source to observer, coloured by log10 t_on pre / t_on step), and in the last column
    the field values (dlog_ton) for the same pairs.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_seq_kinematic_v1.py -> figures_out/paper/fig_seq_kinematic_s<seed>_v1.png"""
import os, sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, Normalize
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
SEEDS = [int(v) for v in os.environ.get("FIG_SEEDS", "27,218,199").split(",")]
C0 = np.array([81.0, 88.5]); HALF = 25.0; GREY = "#d4d4d4"; INK = ST.INK
cmA = plt.cm.viridis; nA = LogNorm(1e-4, 1); cmR = plt.cm.YlOrRd; nR = Normalize(0, 1.5); THR = 0.1
ST.apply()
def base(ax, seg, bh):
    ax.set_xlim(C0[0] - HALF, C0[0] + HALF); ax.set_ylim(C0[1] - HALF, C0[1] + HALF); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color("#888888"); s.set_linewidth(0.5)
    ax.add_collection(LineCollection(seg[~bh], colors=GREY, lw=0.25, zorder=1)); ax.add_collection(LineCollection(seg[bh], colors="#666666", lw=0.6, zorder=3))
def note(ax, t): ax.text(0.03, 0.03, t, transform=ax.transAxes, ha="left", va="bottom", fontsize=5.2, color=INK, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6), zorder=10)
for sd in SEEDS:
    G = np.load(os.path.join(EX, "out", "xh_flowpaths_v2", f"v16u9_s{sd}.npz")); X = G["X"]; si, sj = G["si"], G["sj"]; bh = G["bh"]
    seg = np.stack([X[si][:, :2], X[sj][:, :2]], 1); WN = list(G["well_names"]); WP = {w: X[int(k)][:2] for w, k in zip(WN, G["well_nodes"])}
    Zs = np.load(os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si)
    S = np.load(os.path.join(EX, "out", "seq_flowpaths_v3", f"s{sd}.npz")); R = json.load(open(os.path.join(EX, "out", "seq_flowpaths_v3", f"s{sd}.json"), encoding="utf-8"))
    order = R["order"]; W_ = 24.0; xs = [5.0 + k * 25.3 for k in range(7)]; ys = [104.0, 76.0, 48.0, 20.0]
    fig = ST.figure(183, 138); br = np.zeros(len(si), bool)
    for k, h in enumerate(order):
        nm = f"after_{h}"; st = R["steps"][nm]; src = st["source"]; nb = np.asarray(Zs[f"newbr_{h}"], bool) & ~bh; br_old = br.copy(); br |= nb
        op = ((np.log10(Zs[f"b_{nm}"]) - np.log10(Zs["b_pre"])) > 0.1) & ~br & ~bh
        star = lambda ax: ax.plot(*WP[src], marker="*", ms=6, mfc="#ffd400", mec="black", mew=0.4, zorder=12)
        dots = lambda ax: [ax.plot(*WP[w], "o", ms=1.6, mfc="white", mec=INK, mew=0.35, zorder=11) for w in WN if w != src]
        ax = ST.axes(fig, xs[k], ys[0], W_, W_); base(ax, seg, bh)
        ax.add_collection(LineCollection(seg[op], colors="#f28e2b", lw=0.8, zorder=4)); ax.add_collection(LineCollection(seg[br_old], colors="#777777", lw=1.3, zorder=5)); ax.add_collection(LineCollection(seg[nb], colors="black", lw=1.8, zorder=6))
        star(ax); ax.set_title(f"{k + 1}. {h}\n({src.upper()[:4]}-{src[-1]})", fontsize=5.8, color=INK, pad=1.5, linespacing=1.1)
        if k == 0: ax.text(-0.12, 0.5, "changes so far", transform=ax.transAxes, rotation=90, ha="right", va="center", fontsize=6, color=INK)
        ax = ST.axes(fig, xs[k], ys[1], W_, W_); base(ax, seg, bh); a = S[f"a_{h}_after"]; m = a >= 1e-4; o = np.argsort(a[m])
        ax.add_collection(LineCollection(seg[m][o], colors=cmA(nA(a[m][o])), lw=0.4 + 1.2 * nA(a[m][o]), zorder=4)); dots(ax); star(ax)
        note(ax, f"Q ×{st['after']['Q'] / st['before']['Q']:.2f}")
        if k == 0: ax.text(-0.12, 0.5, "steady flow share", transform=ax.transAxes, rotation=90, ha="right", va="center", fontsize=6, color=INK)
        ax = ST.axes(fig, xs[k], ys[2], W_, W_); base(ax, seg, bh); wp = S[f"wp_{h}_after"].astype(bool)
        ax.add_collection(LineCollection(seg[wp], colors="#1f77b4", lw=0.8, zorder=4)); ax.add_collection(LineCollection(seg[wp & br], colors="black", lw=1.4, zorder=5))
        b1 = st["after"]["bottlenecks"]; b0 = st["before"]["bottlenecks"]
        for w, v in b1.items():
            if v["seg"] >= 0: ax.plot(*seg[v["seg"]].mean(0), marker="x", ms=3.2, mew=0.9, color="#d62728", zorder=9)
        d = [b1[w]["bottleneck_logT"] - b0[w]["bottleneck_logT"] for w in b1 if np.isfinite(b1[w]["bottleneck_logT"]) and np.isfinite(b0[w]["bottleneck_logT"])]
        dots(ax); star(ax); note(ax, f"Δbottleneck {np.median(d):+.2f}" if d else "no path")
        if k == 0: ax.text(-0.12, 0.5, "widest paths", transform=ax.transAxes, rotation=90, ha="right", va="center", fontsize=6, color=INK)
        ax = ST.axes(fig, xs[k], ys[3], W_, W_); base(ax, seg, bh); ln, cl = [], []
        for p, v in st["responses"].items():
            if v["gain"] is not None and v["gain"] > THR:
                s_, o_ = p.split(">"); ln.append([WP[s_], WP[o_]]); cl.append(v["gain"])
        if ln: o = np.argsort(cl); ax.add_collection(LineCollection(np.array(ln)[o], colors=cmR(nR(np.array(cl)[o])), lw=0.9, zorder=6))
        dots(ax); star(ax); note(ax, f"{len(ln)} pairs earlier")
        if k == 0: ax.text(-0.12, 0.5, "model responses", transform=ax.transAxes, rotation=90, ha="right", va="center", fontsize=6, color=INK)
    ax = ST.axes(fig, xs[6], ys[3], W_, W_); base(ax, seg, bh); ln, cl = [], []
    for p, g in R["field"].items():
        if g > THR: s_, o_ = p.split(">"); ln.append([WP[s_], WP[o_]]); cl.append(g)
    o = np.argsort(cl); ax.add_collection(LineCollection(np.array(ln)[o], colors=cmR(nR(np.array(cl)[o])), lw=0.9, zorder=6))
    [ax.plot(*WP[w], "o", ms=1.6, mfc="white", mec=INK, mew=0.35, zorder=11) for w in WN]; note(ax, f"{len(ln)} pairs earlier")
    ax.set_title("field\n(whole sequence)", fontsize=5.8, color=INK, pad=1.5, linespacing=1.1)
    ax = ST.axes(fig, xs[6] + 2, ys[1] + 4, 2.2, W_ - 8); cb = fig.colorbar(plt.cm.ScalarMappable(nA, cmA), cax=ax, extend="min"); cb.set_label("flow share", fontsize=5.6); cb.ax.tick_params(labelsize=5)
    ax = ST.axes(fig, 70, 9.5, 60, 1.6); cb = fig.colorbar(plt.cm.ScalarMappable(nR, cmR), cax=ax, orientation="horizontal", extend="max"); cb.set_label("row 4: onset earlier than before stimulation, log₁₀ t_on pre / t_on", fontsize=5.6); cb.ax.tick_params(labelsize=5)
    fig.text(xs[6] / 183, (ys[0] + 21) / 138, "orange: local opening\ngrey: earlier bridges\nblack: bridges of this step\nx: bottleneck of a path\n★: stimulated interval", ha="left", va="top", fontsize=5.4, color=INK, linespacing=1.3)
    fig.text(0.5, 0.997, f"Network {sd} (v16u9): step-by-step reconstruction of the stimulations", ha="center", va="top", fontsize=7, color=INK)
    stem = os.path.join(ROOT, "figures_out", "paper", f"fig_seq_kinematic_s{sd}_v1")
    # Shows: Step-by-step reconstruction of one network: six columns, one per stimulation in field order, with changes so far, steady flow share and widest paths from the stimulated interval, and model pairs with earlier onsets; last column the field pairs.
    # Methods:
    # 1. Step states: after each stimulation, the maximum of the GK9o2m increments of the stimulations done so far (scen_v29_seq); the last step equals GK9o2m.
    # 2. Steady share: radial steady flow from the stimulated interval to the 160 m edge, Jacobi-scaled and refined LU solve, QC gated at 1e-8 (seq_flowpaths_v3).
    # 3. Widest paths: tie-robust maximum spanning tree on log T; bottleneck = smallest log T on each path; change = after minus before the step, median over intervals.
    # 4. Model responses: field pairs with finite field onset change; onset ratio pre/step with onsets floored at 20 s; drawn where above 0.1 log10 units.
    # 5. Field column: dlog_ton of the same pairs from out/onset/pairs.csv, same 0.1 threshold.
    if os.environ.get("FIG_DEBUG"): print(sd, ST.check(fig)); fig.savefig(f"/tmp/{os.path.basename(stem)}.png", dpi=150)
    else: ST.save(fig, stem)
    plt.close(fig)
