"""Supplementary gallery of invasion-percolation behaviours (descriptive; frozen PERC4 rows, R = 25 m, 10 injection intervals x 14 networks).
Categories (pre-stated): same binding segment & dT* > +0.05 'opened in place'; same & dT* < -0.05 'tightened in place'; same & |dT*| <= 0.05
'unchanged'; different segment & dr_b > +0.5 m 'moved outward'; < -0.5 m 'moved inward'; else 'moved, similar distance'.
Selection rule (pre-stated, no visual choice): per category, the case whose key change is closest to the category median
(dT* for the in-place / unchanged categories, dr_b for the moved categories); ties -> lowest network seed.
-> figures_out/ip_gallery_fig.{png,pdf,svg}"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from perc4_radial_theory import invasion_from, STRUCT
FIG = os.path.join(HERE, "figures_out")
for e in ("png", "pdf", "svg"): assert not os.path.exists(f"{FIG}/ip_gallery_fig_2.{e}")
D = pd.read_csv(f"{FIG}/perc4_summary_rows.csv"); D = D[D.R == 25]
P = D.pivot_table(index=["seed", "k"], columns="st", values=["bseg", "rb", "PC"]).reset_index()
P.columns = ["_".join([x for x in c if x]) for c in P.columns]
P["same"] = P["bseg_pre"] == P["bseg_post"]; P["dT"] = P["PC_post"] - P["PC_pre"]; P["dr"] = P["rb_post"] - P["rb_pre"]
P["cat"] = np.select([P.same & (P.dT > 0.05), P.same & (P.dT < -0.05), P.same, ~P.same & (P.dr > 0.5), ~P.same & (P.dr < -0.5)],
                     ["opened in place", "tightened in place", "unchanged", "moved outward", "moved inward"], "moved, similar distance")
ORDER = ["opened in place", "tightened in place", "unchanged", "moved outward", "moved inward", "moved, similar distance"]
pick = {}
for c in ORDER:
    q = P[P.cat == c].copy(); key = "dT" if c in ORDER[:3] else "dr"; m = q[key].median()
    q["dist"] = (q[key] - m).abs(); pick[c] = q.sort_values(["dist", "seed"]).iloc[0]
print({c: (int(r.seed), r.k) for c, r in pick.items()})
plt.rcParams.update({"font.size": 7.5, "font.family": "DejaVu Sans"})
GREY = "#8a8a8a"; SOFT = "#555555"; PRE = "#2a6fb0"; POST = "#d9771c"
import inv1_core as I; I.configure(); import adjoint_loc_v1 as J
fig = plt.figure(figsize=(7.2, 4.9))
pos = [[0.02 + 0.245 * j, 0.59, 0.215, 0.33] for j in range(4)] + [[0.02 + 0.245 * j, 0.18, 0.215, 0.33] for j in range(2)]
cache = {}
for idx, c in enumerate(ORDER):
    r = pick[c]; seed, k = int(r.seed), r.k; ax = fig.add_axes(pos[idx])
    if seed not in cache:
        fw = I.Forward(seed); net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(X)
        o = np.argsort(np.r_[si, sj], kind="stable"); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
        a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
        x1, x2 = J.load_state(seed); ne = I.NE; TL = {}
        for st in ("pre", "post"):
            mT = x1[:ne] + (x2[:ne] if st == "post" else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == "post" else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); TL[st] = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
        cache[seed] = (net, X, si, sj, n, a_to, a_seg, ptr, TL)
    net, X, si, sj, n, a_to, a_seg, ptr, TL = cache[seed]; segs = np.stack([X[si], X[sj]], 1)
    s0 = int(net.wells[k]); dd = np.hypot(*(X - X[s0]).T); res = {}
    for st in ("pre", "post"):
        Tq, rq, sq = invasion_from(n, ptr, a_to, TL[st][a_seg], a_seg, s0, dd); jR = np.flatnonzero(rq >= 25)[0]; jb = int(np.argmin(Tq[:jR + 1]))
        res[st] = dict(seg=sq[:jR + 1], b=int(sq[jb]), T=float(Tq[jb]))
        assert int(sq[jb]) == int(r[f"bseg_{st}"]), "rerun differs from frozen PERC4"
    W = max(8.0, max(r.rb_pre, r.rb_post) + 5.0)
    ax.add_collection(LineCollection(segs, colors="#e2e2e2", lw=0.3))
    ax.add_collection(LineCollection(segs[res["pre"]["seg"]], colors=PRE, lw=2.4, alpha=0.55))
    ax.add_collection(LineCollection(segs[res["post"]["seg"]], colors=POST, lw=0.9))
    for st, col, mk in (("pre", PRE, "o"), ("post", POST, "s")):
        ax.plot(*segs[res[st]["b"]].mean(0), mk, ms=8, mfc="none", mec=col, mew=1.6, zorder=7)
    ax.plot(*X[s0], "v", ms=6, color="black", zorder=6)
    ax.set_xlim(X[s0][0] - W, X[s0][0] + W); ax.set_ylim(X[s0][1] - W, X[s0][1] + W); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    sb = 5 if W < 15 else 10; x0s, y0s = X[s0][0] + W - sb - 0.15 * W, X[s0][1] + W - 0.12 * W
    ax.plot([x0s, x0s + sb], [y0s, y0s], color="black", lw=1.4, solid_capstyle="butt", zorder=9)
    ax.text(x0s + sb / 2, y0s + 0.03 * W, f"{sb} m", ha="center", va="bottom", fontsize=6, zorder=9)
    for sp in ax.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    ax.set_title(f"{'abcdef'[idx]}  {c}", loc="left", fontsize=7.2, fontweight="bold")
    ax.text(0, -0.03, f"{k.upper()} ({STRUCT[k]}), network r{seed}\nr$_b$ {r.rb_pre:.1f} → {r.rb_post:.1f} m, ΔT* {r.dT:+.2f}", transform=ax.transAxes,
            va="top", fontsize=6, color=SOFT)
axb = fig.add_axes([0.66, 0.21, 0.31, 0.27])
cnt = [int((P.cat == c).sum()) for c in ORDER]
axb.barh(range(6), cnt, color="#555555", height=0.6); axb.set_yticks(range(6)); axb.set_yticklabels(["a opened", "b tightened", "c unchanged", "d outward", "e inward", "f similar r"], fontsize=6.3)
axb.invert_yaxis(); axb.set_xlabel("cases (of 140)", fontsize=6.5)
for sp in axb.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
axb.tick_params(colors=SOFT, width=0.7); axb.set_title("g  How often", loc="left", fontsize=7.5, fontweight="bold")
axb.plot([], [], color=PRE, lw=2.4, alpha=0.55, label="invaded, pre"); axb.plot([], [], color=POST, lw=0.9, label="invaded, post")
axb.plot([], [], "o", mfc="none", mec=PRE, mew=1.4, ms=6, label="bottleneck pre"); axb.plot([], [], "s", mfc="none", mec=POST, mew=1.4, ms=6, label="bottleneck post")
fig.legend(*axb.get_legend_handles_labels(), frameon=False, fontsize=6.2, loc="lower left", bbox_to_anchor=(0.02, 0.035), ncol=4)
fig.text(0.02, 0.005, "Invasion percolation from the injection interval (▼) to 25 m, pre and post. Each panel is the case closest to its category's median change (rule set before drawing).\n"
         "Note: the rule picked four S3.2 intervals, whose INV1 change is unstable.\nCategories from the binding segment (same or different) and ΔT* or Δr$_b$. Element-wise INV1 changes; not a field result.",
         fontsize=5.8, color=SOFT)
for e in ("png", "pdf", "svg"): fig.savefig(f"{FIG}/ip_gallery_fig_2.{e}", dpi=300)
print("ok")
