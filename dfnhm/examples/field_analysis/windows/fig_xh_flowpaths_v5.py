"""fig_xh_flowpaths_v5 (30 Dec 2026, DESCRIPTIVE; v4 plus: a source isolated in a network (invasion binding at the log T floor, <= -14,
before and after) gets a note in place of its flow maps, whose shares are then meaningless; the per-observer panel counts coinciding points; plan "Flow paths, critical paths, seismicity and step-by-step states on the v16u9
reference", approved 13:10): one figure per key source and network from out/xh_flowpaths_v2 (v16u9 reference, pre' vs GK9o2m).
Rows: (1) radial steady flow share |q|/Q; (2) transient flow share (volume through each segment up to the field window end / Q t_end);
(3) invasion percolation from the source until the cluster reaches 25 m, coloured by invasion order, x = binding constriction, dashed
circle 25 m; third column: what the stimulation changed (K9o2 bridges black, local opening orange); (4) widest (critical) paths from the
source to every packed interval (tie-robust Kruskal, as critbond_tr_v2), x = bottleneck segment of each path; third column: bottleneck
log T before vs after per observer. Columns: before (pre'), after (GK9o2m), change. View: 53 m square around (81, 88.5).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_xh_flowpaths_v4.py -> figures_out/paper/fig_xh_<source>_s<seed>_v5.png"""
import os, sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm, Normalize
from matplotlib.lines import Line2D as Ln
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
D = os.path.join(EX, "out", "xh_flowpaths_v2"); FIG = os.path.join(ROOT, "figures_out", "paper")
SEEDS = [int(v) for v in os.environ.get("FIG_SEEDS", "27,218,199").split(",")]; SRC = {"inj1p1": "INJ1-1 (S1)", "inj1p4": "INJ1-4 (S3.1)", "inj2p4": "INJ2-4 (S3, linking fracture)", "inj1p2": "INJ1-2 (S1)", "prp1p1": "PRP1-1"}
C0 = np.array([81.0, 88.5]); HALF = 26.5; ext = (C0[0] - HALF, C0[0] + HALF, C0[1] - HALF, C0[1] + HALF)
ST.apply(); INK, GREY = "#222222", "#d4d4d4"
cmA = plt.cm.viridis; nA = LogNorm(1e-4, 1); cmD = plt.cm.RdBu_r; nD = TwoSlopeNorm(0, -2, 2); cmI = plt.cm.plasma
def base(ax, seg, bh):
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color("#888888"); s.set_linewidth(0.5)
    ax.add_collection(LineCollection(seg[bh], colors="#555555", lw=0.9, zorder=3))
def wells(ax, X, names, nodes, src):
    for w, k in zip(names, nodes):
        p = X[int(k)][:2]
        if w == src: ax.plot(*p, marker="*", ms=7, mfc="#ffd400", mec="black", mew=0.5, zorder=8)
        else: ax.plot(*p, "o", ms=2.6, mfc="white", mec=INK, mew=0.5, zorder=7)
def share(ax, seg, bh, a):
    m = (a >= 1e-4) & ~bh; ax.add_collection(LineCollection(seg[~m & ~bh], colors=GREY, lw=0.3, zorder=1))
    o = np.argsort(a[m]); ax.add_collection(LineCollection(seg[m][o], colors=cmA(nA(a[m][o])), lw=0.5 + 1.6 * nA(a[m][o]), zorder=2))
def change(ax, seg, bh, a0, a1, bridged):
    m = (np.maximum(a0, a1) >= 1e-3) & ~bh; d = np.clip(np.log10(np.maximum(a1, 1e-12) / np.maximum(a0, 1e-12)), -2, 2)
    ax.add_collection(LineCollection(seg[~m & ~bh], colors=GREY, lw=0.3, zorder=1)); o = np.argsort(np.abs(d[m]))
    ax.add_collection(LineCollection(seg[m][o], colors=cmD(nD(d[m][o])), lw=0.6 + 0.6 * np.abs(d[m][o]), zorder=2))
    ax.add_collection(LineCollection(seg[bridged], colors="black", lw=1.6, zorder=4))
def widest_paths(si, sj, lr, src_node, targets):
    n = int(max(si.max(), sj.max())) + 1; o = np.lexsort((np.arange(len(lr)), -np.round(lr, 9))); par = np.arange(n); adj = [[] for _ in range(n)]
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in o:
        if not np.isfinite(lr[e]) or lr[e] < -14: continue
        u, v = f(si[e]), f(sj[e])
        if u == v: continue
        par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
    prev = {src_node: (-1, -1)}; st = [src_node]
    while st:
        x = st.pop()
        for y, e in adj[x]:
            if y not in prev: prev[y] = (x, e); st.append(y)
    out = {}
    for t in targets:
        if t not in prev: continue
        es = []; x = t
        while x != src_node: x, e = prev[x]; es.append(e)
        out[t] = es
    return out
saved = []
for src, slab in SRC.items():
    if os.environ.get("FIG_SRC") and src != os.environ["FIG_SRC"]: continue
    for sd in SEEDS:
        Z = np.load(os.path.join(D, f"v16u9_s{sd}.npz")); R = json.load(open(os.path.join(D, f"v16u9_s{sd}.json"), encoding="utf-8"))["sources"][src]
        X = Z["X"]; si, sj = Z["si"], Z["sj"]; seg = np.stack([X[si][:, :2], X[sj][:, :2]], 1); bh = Z["bh"]; names, nodes = Z["well_names"], Z["well_nodes"]
        iso = R["pre"]["inv_binding_logT"] <= -14 and R["post"]["inv_binding_logT"] <= -14
        bridged = Z["bridged"]; opened = ((np.log10(Z["b_post"]) - np.log10(Z["b_pre"])) > 0.1) & ~bridged & ~bh
        rg_mu = 9810.0 / 12e-3   # rho g / (12 mu) with mu = 1e-3 Pa s, rho g = 9810 (as the scenario npz)
        fig = ST.figure(183, 236); W_, H_ = 52, 46; xs = [13, 70, 127]; ys = [178, 124, 70, 16]
        # (1) steady, (2) transient
        for i, (key, lab) in enumerate((("a", "steady flow share"), ("tr", "transient flow share"))):
            a0, a1 = Z[f"{key}_{src}_pre"], Z[f"{key}_{src}_post"]
            for j, (cl, a) in enumerate((("before", a0), ("after (GK9o2m)", a1))):
                ax = ST.axes(fig, xs[j], ys[i], W_, H_); base(ax, seg, bh)
                if iso: ax.add_collection(LineCollection(seg[~bh], colors=GREY, lw=0.3, zorder=1)); ax.text(0.5, 0.92, "source isolated in this network:\nno flow map", transform=ax.transAxes, ha="center", va="top", fontsize=5.6, color=INK, bbox=dict(fc="white", ec="none", alpha=0.85))
                else: share(ax, seg, bh, a)
                wells(ax, X, names, nodes, src)
                r = R["pre" if j == 0 else "post"]; extra = f"d_Q {r['d_Q']:.3f}, L90 {r['L90']:.3f}" if key == "a" else "S3 %.2f, S1 %.2f, bridges %.2f" % tuple(r["transient_share"][z] for z in ("S3", "S1", "bridge"))
                ax.set_title(f"{lab}, {cl}\n{extra}", fontsize=5.6, color=INK, pad=2, linespacing=1.2)
            ax = ST.axes(fig, xs[2], ys[i], W_, H_); base(ax, seg, bh)
            if iso: ax.add_collection(LineCollection(seg[~bh], colors=GREY, lw=0.3, zorder=1)); ax.add_collection(LineCollection(seg[bridged], colors="black", lw=1.6, zorder=4))
            else: change(ax, seg, bh, a0, a1, bridged)
            wells(ax, X, names, nodes, src)
            ax.set_title(f"{lab}: log₁₀(after / before)" + (f"\nbackbone Jaccard {R['change']['jaccard_backbone']:.2f}" if key == "a" else "\nblack = K9o2 bridges"), fontsize=5.6, color=INK, pad=2, linespacing=1.2)
        # (3) invasion
        for j, stt in enumerate(("pre", "post")):
            ax = ST.axes(fig, xs[j], ys[2], W_, H_); base(ax, seg, bh); inv = Z[f"inv_{src}_{stt}"]; ax.add_collection(LineCollection(seg[~bh], colors=GREY, lw=0.3, zorder=1))
            if len(inv): ax.add_collection(LineCollection(seg[inv], colors=cmI(np.linspace(0, 0.9, len(inv))), lw=1.2, zorder=2))
            r = R[stt]; bseg = r["inv_binding_seg"]; ax.plot(*seg[bseg].mean(0), marker="x", ms=6, mew=1.4, color="#d62728", zorder=9)
            s0 = X[int(nodes[list(names).index(src)])][:2]; ax.add_patch(plt.Circle(s0, 25, fill=False, ls="--", lw=0.6, ec="#666666", zorder=2)); wells(ax, X, names, nodes, src)
            ax.set_title(f"invasion to 25 m, {'before' if j == 0 else 'after'}\nbinding log T {r['inv_binding_logT']:.2f} at {r['inv_binding_r']:.0f} m ({r['inv_binding_zone']})", fontsize=5.6, color=INK, pad=2, linespacing=1.2)
        ax = ST.axes(fig, xs[2], ys[2], W_, H_); base(ax, seg, bh); ax.add_collection(LineCollection(seg[~bh], colors=GREY, lw=0.3, zorder=1))
        ax.add_collection(LineCollection(seg[opened], colors="#f28e2b", lw=1.1, zorder=3)); ax.add_collection(LineCollection(seg[bridged], colors="black", lw=1.8, zorder=4)); wells(ax, X, names, nodes, src)
        ax.set_title("what changed\nbridges (black), local opening (orange)", fontsize=5.6, color=INK, pad=2, linespacing=1.2)
        # (4) critical paths
        tg = [int(k) for w, k in zip(names, nodes) if w != src]; s0n = int(nodes[list(names).index(src)])
        for j, (stt, bkey) in enumerate((("pre", "b_pre"), ("post", "b_post"))):
            ax = ST.axes(fig, xs[j], ys[3], W_, H_); base(ax, seg, bh); ax.add_collection(LineCollection(seg[~bh], colors=GREY, lw=0.3, zorder=1))
            lr = np.log10(rg_mu * Z[bkey] ** 3); lrc = np.where(bh, lr.max() + 5, lr); P = widest_paths(si, sj, lrc, s0n, tg); used = np.zeros(len(si), bool)
            for t, es in P.items(): used[es] = True
            ax.add_collection(LineCollection(seg[used & ~bh], colors="#1f77b4", lw=1.0, zorder=2))
            for w, pr in R[stt]["pairs"].items():
                if pr["binding_seg"] >= 0: ax.plot(*seg[pr["binding_seg"]].mean(0), marker="x", ms=4.5, mew=1.1, color="#d62728", zorder=9)
            if stt == "post": ax.add_collection(LineCollection(seg[bridged & used], colors="black", lw=1.6, zorder=3))
            wells(ax, X, names, nodes, src); ax.set_title(f"widest paths, {'before' if j == 0 else 'after'}\nx = bottleneck of each path" + ("; black = bridge" if stt == "post" else ""), fontsize=5.6, color=INK, pad=2, linespacing=1.2)
        ax = ST.axes(fig, xs[2] + 8, ys[3] + 3, W_ - 10, H_ - 6)
        b0 = np.array([R["pre"]["pairs"][w]["bottleneck_logT"] for w in R["pre"]["pairs"]], float); b1 = np.array([R["post"]["pairs"][w]["bottleneck_logT"] for w in R["post"]["pairs"]], float)
        ok = np.isfinite(b0) & np.isfinite(b1); lo_, hi_ = np.nanmin(np.r_[b0[ok], b1[ok]]) - 0.3 if ok.any() else -10, np.nanmax(np.r_[b0[ok], b1[ok]]) + 0.3 if ok.any() else -4
        ax.plot([lo_, hi_], [lo_, hi_], color="#888888", lw=0.6, zorder=1); ax.plot(b0[ok], b1[ok], "o", ms=3, mfc="#1f77b4", mec="white", mew=0.4, zorder=3)
        ax.set_xlim(lo_, hi_); ax.set_ylim(lo_, hi_); ax.set_xlabel("bottleneck log T before", fontsize=5.8); ax.set_ylabel("after", fontsize=5.8); ax.tick_params(labelsize=5)
        nu = len(set(zip(np.round(b0[ok], 2), np.round(b1[ok], 2)))); ax.set_title(f"per observer (n = {int(ok.sum())}" + (f", {nu} distinct)" if nu < ok.sum() else ")"), fontsize=5.6, color=INK, pad=2)
        cb = fig.colorbar(plt.cm.ScalarMappable(nA, cmA), cax=ST.axes(fig, 30, 9.0, 70, 1.6), orientation="horizontal", extend="min"); cb.set_label("flow share (rows 1-2)", fontsize=5.6); cb.ax.tick_params(labelsize=5)
        cb = fig.colorbar(plt.cm.ScalarMappable(nD, cmD), cax=ST.axes(fig, 127, 9.0, 52, 1.6), orientation="horizontal", extend="both"); cb.set_label("log₁₀ change (rows 1-2)", fontsize=5.6); cb.ax.tick_params(labelsize=5)
        fig.text(0.5, 0.997, f"Source {slab}, network {sd} (v16u9): flow, invasion and critical paths before and after stimulation", ha="center", va="top", fontsize=7, color=INK)
        # Shows: Flow, invasion and widest paths from one field source in one v16u9 network: map panels before (pre'), after (GK9o2m) and their change, plus bottleneck log T before vs after per observer.
        # Changed: source isolated in a network gets a note instead of flow maps; per-observer panel counts distinct points.
        # Methods:
        # 1. Apertures of the pre' and GK9o2m states of the v16u9 reference (out/scen_gk9_v29_link); bridges are the K9o2 bridges.
        # 2. Steady share: radial steady flow from the source to the closed 160 m edge's far field, |q|/Q per segment (xh_flowpaths_v2).
        # 3. Transient share: volume through each segment up to the field window end over the injected volume (TR-BDF2, calibrated storage; balance error <= 3e-8).
        # 4. Invasion percolation from the source to 25 m; binding constriction = widest-path bottleneck to the 25 m front.
        # 5. Widest paths to every packed interval from a tie-robust maximum spanning tree (as critbond_tr_v2); x marks each path's bottleneck.
        # 6. Change maps: log10 of after/before share where either exceeds 1e-3, clipped to +-2.
        stem = os.path.join(FIG, f"fig_xh_{src}_s{sd}_v5")
        if os.environ.get("FIG_DEBUG"): print(src, sd, ST.check(fig)); fig.savefig(f"/tmp/{os.path.basename(stem)}.png", dpi=150)
        else: ST.save(fig, stem); saved.append(stem)
        plt.close(fig)
print("saved", len(saved))
