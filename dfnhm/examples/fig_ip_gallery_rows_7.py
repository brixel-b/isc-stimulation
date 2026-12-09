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
for e in ("png", "pdf", "svg"): assert not os.path.exists(f"{FIG}/ip_gallery_rows_fig_7.{e}")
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
GREY = "#8a8a8a"; SOFT = "#555555"; PRE = "#2a6fb0"; POST = "#d9771c"; RED = "#c8443a"
import inv1_core as I; I.configure(); import adjoint_loc_v1 as J
from matplotlib.colors import TwoSlopeNorm
def offview(ax, X0_, p, col, mk, W):
    d = p - X0_; m = np.max(np.abs(d))
    if m <= W * 0.97: return False
    q = X0_ + d * (W * 0.9 / m); ax.plot(*q, mk, ms=7, mfc="white", mec=col, mew=1.5, zorder=12)
    ax.annotate("", xy=X0_ + d * (W * 0.99 / m), xytext=q, arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, mutation_scale=7), zorder=12)
    ax.text(*(X0_ + d * (W * 0.72 / m)), f"{np.hypot(*d):.0f} m", fontsize=5.6, color=col, ha="center", va="center", zorder=12,
            bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.85))
    return True
fig = plt.figure(figsize=(7.2, 10.9)); cache = {}; PCURVE = []; AXP = []
Wd = 0.18; H = Wd * 7.2 / 10.9; X0 = [0.165, 0.355, 0.545, 0.775]; Y0 = [0.825 - i * 0.145 for i in range(6)]
LIM = 1.5; norm = TwoSlopeNorm(0, -LIM, LIM)
WCOM = 10.0
for idx, c in enumerate(ORDER):
    r = pick[c]; seed, k = int(r.seed), r.k
    if seed not in cache:
        fw = I.Forward(seed); net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(X)
        o = np.argsort(np.r_[si, sj], kind="stable"); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
        a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
        x1, x2 = J.load_state(seed); ne = I.NE; TL = {}
        for st in ("pre", "post"):
            mT = x1[:ne] + (x2[:ne] if st == "post" else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == "post" else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); TL[st] = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
        cache[seed] = (net, X, si, sj, n, a_to, a_seg, ptr, TL, fw, x1, x2, ne)
    net, X, si, sj, n, a_to, a_seg, ptr, TL, fw, x1, x2, ne = cache[seed]; segs = np.stack([X[si], X[sj]], 1)
    s0 = int(net.wells[k]); dd = np.hypot(*(X - X[s0]).T); res = {}
    for st in ("pre", "post"):
        Tq, rq, sq = invasion_from(n, ptr, a_to, TL[st][a_seg], a_seg, s0, dd); jR = np.flatnonzero(rq >= 25)[0]; jb = int(np.argmin(Tq[:jR + 1]))
        res[st] = dict(seg=sq[:jR + 1], b=int(sq[jb]), T=float(Tq[jb]))
        assert int(sq[jb]) == int(r[f"bseg_{st}"]), "rerun differs from frozen PERC4"
    W = WCOM; axs = [fig.add_axes([X0[j], Y0[idx], Wd, H]) for j in range(3)]
    for j, (st, col) in enumerate((("pre", PRE), ("post", POST))):
        ax = axs[j]; ax.add_collection(LineCollection(segs, colors="#e2e2e2", lw=0.3))
        ax.add_collection(LineCollection(segs[res[st]["seg"]], colors=col, lw=0.9))
        mb = segs[res[st]["b"]].mean(0); ax.plot(*mb, "*", ms=11, color=RED, mec="white", mew=0.6, zorder=7)
        offview(ax, X[s0], mb, RED, "*", W)
        ax.text(0.03, 0.03, f"T* = 10$^{{{res[st]['T']:.2f}}}$, r$_b$ = {np.hypot(*(mb - X[s0])):.1f} m", transform=ax.transAxes, fontsize=5.6,
                color=SOFT, bbox=dict(fc="white", ec="none", pad=0.8, alpha=0.85), zorder=10)
    ax = axs[2]; d = TL["post"] - TL["pre"]; ch = np.abs(d) > 0.05
    ax.add_collection(LineCollection(segs[~ch], colors="#e6e6e6", lw=0.3))
    lc = LineCollection(segs[ch], array=d[ch], cmap="RdBu_r", norm=norm, lw=1.3); ax.add_collection(lc)
    inv = np.zeros(len(si), bool); inv[res["pre"]["seg"]] = True; inv[res["post"]["seg"]] = True
    ax.add_collection(LineCollection(segs[inv], colors="black", lw=0.45, zorder=5))
    for st, col, mk in (("pre", PRE, "o"), ("post", POST, "s")):
        ax.plot(*segs[res[st]["b"]].mean(0), mk, ms=7, mfc="none", mec=col, mew=1.5, zorder=7); offview(ax, X[s0], segs[res[st]["b"]].mean(0), col, mk, W)
    # 4th column: simulated constant-rate test at the interval (same rate pre/post), dp/Q and Bourdet derivative
    axp = fig.add_axes([X0[3], Y0[idx], Wd, H]); tt = np.asarray(fw.grid(1.0, 1.0e4, 12)); Qv = fw.PD.FAC * 100.0 * fw.PD.MLMIN / fw.cc.H
    for st, col in (("pre", PRE), ("post", POST)):
        mT = x1[:ne] + (x2[:ne] if st == "post" else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == "post" else 0)
        b, sto = fw.properties(mT, mS, x1[2 * ne]); sol = fw.LT(fw.m, b=b, s=sto); out = fw.fxh(fw.m, k, [], Qv, tt, sol)
        t_ = np.asarray(out["t"]); p_ = np.asarray(out["dp_well"]) / 1e3 / 100.0; ok = t_ > 0; t_, p_ = t_[ok], p_[ok]
        lt = np.log(t_); dp_ = np.gradient(p_, lt); PCURVE.append(p_.max())
        axp.loglog(t_, p_, color=col, lw=1.1); axp.loglog(t_[dp_ > 0], dp_[dp_ > 0], color=col, lw=0.9, ls="--")
    axp.set_xlim(1, 1e4); axp.tick_params(labelsize=5.5, width=0.6, length=2, pad=1, colors=SOFT)
    for sp in axp.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    if idx == 5: axp.set_xlabel("time (s)", fontsize=6.3, labelpad=1)
    axp.set_ylabel("Δp/Q", fontsize=6, labelpad=0); AXP.append(axp)
    for ax in axs:
        ax.plot(*X[s0], "v", ms=5.5, color="black", zorder=6)
        ax.set_xlim(X[s0][0] - W, X[s0][0] + W); ax.set_ylim(X[s0][1] - W, X[s0][1] + W); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        sb = 5; x0s, y0s = X[s0][0] + W - sb - 0.12 * W, X[s0][1] + W - 0.12 * W
        ax.add_patch(plt.Rectangle((x0s - 0.04 * W, y0s - 0.06 * W), sb + 0.08 * W, 0.16 * W, fc="white", ec="none", alpha=0.85, zorder=8))
        ax.plot([x0s, x0s + sb], [y0s, y0s], color="black", lw=1.3, solid_capstyle="butt", zorder=9)
        ax.text(x0s + sb / 2, y0s + 0.02 * W, f"{sb} m", ha="center", va="bottom", fontsize=5.6, zorder=9)
        for sp in ax.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    fig.text(0.015, Y0[idx] + H * 0.74, f"{"abcdef"[idx]}  " + c.replace(", ", ",\n    ").replace(" in place", "\n    in place"), fontsize=7.5, fontweight="bold", va="center")
    fig.text(0.015, Y0[idx] + H * 0.53, f"n = {int((P.cat == c).sum())} of 140", fontsize=6.3, color=SOFT, va="center")
    fig.text(0.015, Y0[idx] + H * 0.32, f"{k.upper()} ({STRUCT[k]})\nnetwork r{seed}\nΔT* {r.dT:+.2f}, Δr$_b$ {r.dr:+.1f} m", fontsize=6.0, color=SOFT, va="center")
for a_ in AXP: a_.set_ylim(min(a_.get_ylim()[0] for a_ in AXP), max(a_.get_ylim()[1] for a_ in AXP))
for j, t in enumerate(["Before stimulation", "After stimulation", "Δ log T (post − pre)", "Pressure at interval"]):
    fig.text(X0[j], 0.985, t, fontsize=7.8, fontweight="bold", va="top")
cb = fig.add_axes([0.555, 0.95, 0.165, 0.006]); cc = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="RdBu_r"), cax=cb, orientation="horizontal")
cc.ax.tick_params(labelsize=5.5, pad=1)
fig.text(0.165, 0.952, "coloured: invaded route; ★ bottleneck; ▼ interval", fontsize=5.8, color=SOFT)
fig.text(0.775, 0.952, "Δp/Q (kPa per ml/min), solid;\nderivative, dashed; blue pre, orange post", fontsize=5.8, color=SOFT)
fig.text(0.015, 0.005, f"Invasion percolation from the injection interval to 25 m; maps ±{WCOM:.0f} m around the interval; arrows point to bottlenecks outside the view (distance from the interval).\nRight column: change in segment log T, black = invaded route (pre ∪ post), "
         "○/□ = bottleneck pre/post. Right: simulated constant-rate injection at the interval (same rate pre/post; INV1 model, drained tunnel),\nΔp/Q and Bourdet derivative d(Δp/Q)/d ln t. Each row is the case closest to its category's median change (rule set before drawing); the rule picked four S3.2 intervals, "
         "whose INV1 change is unstable.\nCategories from the binding segment (same or different) and ΔT* or Δr$_b$; 10 injection intervals × 14 networks. "
         "Element-wise INV1 changes; not a field result.", fontsize=5.8, color=SOFT)
for e in ("png", "pdf", "svg"): fig.savefig(f"{FIG}/ip_gallery_rows_fig_7.{e}", dpi=300)
print("ok")
