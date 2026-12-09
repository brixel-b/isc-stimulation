"""Figure: critical path in the pre- and post-stimulation DFN and its bottleneck (descriptive; frozen PERC2/PERC6 outputs for d-e).
Showcase rule (stated before drawing): network whose Delta log T*_LR (PERC2) is closest to the median Delta log T*_LR (+0.12) -> computed below.
(a, b) PRE / POST: critical cluster = segments with T >= T*_LR in the cluster that first spans left-right (invasion, highest T first);
        bottleneck = the segment whose addition completes the spanning (T = T*_LR).
(c) Delta log T (POST - PRE) of segments, with PRE/POST bottlenecks.
(d) K_eff,LR vs T*_LR across the 14 networks, PRE -> POST (PERC2).
(e) Radial (R = 20 m) change: Delta log T_app vs Delta log T* for all sources (PERC6, c = 1).  -> figures_out/cp_link_fig.{png,pdf,svg}"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import spearmanr
FIG = os.path.join(HERE, "figures_out")
for e in ("png", "pdf", "svg"): assert not os.path.exists(f"{FIG}/cp_link_fig_11.{e}")
P2 = json.load(open(f"{FIG}/perc2_summary.json"))["per_realisation"]
dT = {int(s): r["post"]["logTstar_LR"] - r["pre"]["logTstar_LR"] for s, r in P2.items()}
med = float(np.median(list(dT.values()))); SEED = min(dT, key=lambda s: abs(dT[s] - med))
print("showcase", SEED, "dT*", round(dT[SEED], 3), "median", round(med, 3))
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
GREY = "#8a8a8a"; SOFT = "#555555"; PRE = "#2a6fb0"; POST = "#d9771c"; RED = "#c8443a"

import inv1_core as I; I.configure(); import adjoint_loc_v1 as J
fw = I.Forward(SEED); net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(X)
segs = np.stack([X[si], X[sj]], 1); x1, x2 = J.load_state(SEED); ne = I.NE; TL = {}
for st in ("pre", "post"):
    mT = x1[:ne] + (x2[:ne] if st == "post" else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == "post" else 0)
    b, _ = fw.properties(mT, mS, x1[2 * ne]); TL[st] = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))


def critical(Tl):
    order = np.argsort(-Tl); par = np.arange(n + 2); A, B = n, n + 1
    def f(i):
        r = i
        while par[r] != r: r = par[r]
        while par[i] != r: par[i], i = r, par[i]
        return r
    for x in net.side["left"]: par[f(x)] = f(A)
    for x in net.side["right"]: par[f(x)] = f(B)
    for k in order:
        u, v = f(si[k]), f(sj[k])
        if u == v: continue
        par[u] = v
        if f(A) == f(B):
            on = Tl >= Tl[k]; root = f(A)
            clus = on & np.array([f(si[q]) == root for q in range(len(si))])
            return float(Tl[k]), int(k), clus
    return np.nan, -1, None


from perc4_radial_theory import invasion_from
K_SRC, RR, W = "inj1p4", 20.0, 11.0
s0 = int(net.wells[K_SRC]); dd = np.hypot(*(X - X[s0]).T)
o = np.argsort(np.r_[si, sj], kind="stable"); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
IP = {}
for st in ("pre", "post"):
    Tq, rq, sq = invasion_from(n, ptr, a_to, TL[st][a_seg], a_seg, s0, dd); jR = np.flatnonzero(rq >= RR)[0]
    jb = int(np.argmin(Tq[:jR + 1])); IP[st] = dict(seg=sq[:jR + 1], b=int(sq[jb]), Tb=float(Tq[jb]))
fig = plt.figure(figsize=(7.2, 5.9))
ax = [fig.add_axes([0.03 + 0.325 * i, 0.535, 0.29, 0.385]) for i in range(3)]
axd = fig.add_axes([0.09, 0.14, 0.34, 0.25]); axe = fig.add_axes([0.62, 0.14, 0.34, 0.25])
for a_, st, col, ttl in ((ax[0], "pre", PRE, "a  Before stimulation"), (ax[1], "post", POST, "b  After stimulation")):
    a_.add_collection(LineCollection(segs, colors="#dddddd", lw=0.35))
    a_.add_collection(LineCollection(segs[IP[st]["seg"]], colors=col, lw=2.2))
    bs = IP[st]["b"]; a_.add_collection(LineCollection(segs[[bs]], colors=RED, lw=3.5, zorder=6))
    mb = segs[bs].mean(0); a_.plot(*mb, "*", ms=12, color=RED, mec="white", mew=0.6, zorder=7)
    a_.text(0.0, -0.03, f"bottleneck: r = {np.hypot(*(mb - X[s0])):.1f} m, T* = 10$^{{{IP[st]['Tb']:.2f}}}$ m²/s", transform=a_.transAxes, va="top", fontsize=6.3, color=SOFT)
    a_.set_title(ttl, loc="left", fontsize=8.5, fontweight="bold")
d = TL["post"] - TL["pre"]; ch = np.abs(d) > 0.05; lim = float(np.percentile(np.abs(d[ch]), 98)) if ch.any() else 1
ax[2].add_collection(LineCollection(segs[~ch], colors="#e4e4e4", lw=0.35))
lc = LineCollection(segs[ch], array=d[ch], cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim), lw=2.0); ax[2].add_collection(lc)
for st, col, mk in (("pre", PRE, "o"), ("post", POST, "s")):
    ax[2].plot(*segs[IP[st]["b"]].mean(0), mk, ms=8, mfc="none", mec=col, mew=1.6, zorder=7, label=f"bottleneck {st}")
cb = fig.add_axes([0.70, 0.475, 0.25, 0.008]); c_ = fig.colorbar(lc, cax=cb, orientation="horizontal"); c_.ax.set_title("Δ log T (post − pre)", fontsize=6.3, pad=1); c_.ax.tick_params(labelsize=5.5, pad=1)
ax[2].set_title("c  What stimulation changed", loc="left", fontsize=8.5, fontweight="bold")
inv = np.zeros(len(si), bool); inv[IP["pre"]["seg"]] = True; inv[IP["post"]["seg"]] = True
ax[2].add_collection(LineCollection(segs[inv], colors="black", lw=0.5, zorder=5))
ax[2].plot([], [], color="black", lw=0.8, label="invaded (a ∪ b)")
lg = ax[2].legend(frameon=True, fontsize=6, loc="lower left", handletextpad=0.3, framealpha=0.9, edgecolor="none"); lg.set_zorder(10)
for a_ in ax:
    a_.add_patch(plt.Circle(X[s0], RR, fill=False, ls="--", lw=0.8, color=GREY)); a_.plot(*X[s0], "v", ms=7, color="black", zorder=5)
    a_.set_xlim(X[s0][0] - W, X[s0][0] + W); a_.set_ylim(X[s0][1] - W, X[s0][1] + W); a_.set_aspect("equal"); a_.set_xticks([]); a_.set_yticks([])
    for sp in a_.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    x0s, y0s = X[s0][0] + W - 6.5, X[s0][1] + W - 2.0
    a_.add_patch(plt.Rectangle((x0s - 0.6, y0s - 0.8), 6.2, 2.4, fc="white", ec="none", alpha=0.85, zorder=10))
    a_.plot([x0s, x0s + 5], [y0s, y0s], color="black", lw=1.5, solid_capstyle="butt", zorder=11)
    a_.text(x0s + 2.5, y0s + 0.3, "5 m", ha="center", va="bottom", fontsize=6.3, zorder=11)
# d  radial, per interval (median over the 14 networks), PRE -> POST
A6d = pd.read_csv(f"{FIG}/perc6_summary_rowsAB.csv"); A6d = A6d[(A6d.c == 1.0) & A6d.cls.isin(["INJ", "OBS"])]
Md = A6d.groupby(["k", "st"])[["PC", "logTapp"]].median().unstack("st")
STIM = {"inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"}
for k in Md.index:
    x0, x1_, y0, y1 = Md.loc[k, ("PC", "pre")], Md.loc[k, ("PC", "post")], Md.loc[k, ("logTapp", "pre")], Md.loc[k, ("logTapp", "post")]
    axd.annotate("", xy=(x1_, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.6, mutation_scale=6))
    f_ = k in STIM
    axd.plot(x0, y0, "o", ms=4.5, color=PRE, mfc=PRE if f_ else "white"); axd.plot(x1_, y1, "o", ms=4.5, color=POST, mfc=POST if f_ else "white")
xs = np.r_[Md[("PC", "pre")], Md[("PC", "post")]]; ys = np.r_[Md[("logTapp", "pre")], Md[("logTapp", "post")]]
lo = min(xs.min(), ys.min()) - 0.3; hi = max(xs.max(), ys.max()) + 0.3
axd.plot([lo, hi], [lo, hi], ls="--", color=GREY, lw=0.7); axd.set_xlim(lo, hi); axd.set_ylim(lo, hi)
rl = spearmanr(A6d.PC, A6d.logTapp, nan_policy="omit")[0]
axd.text(lo + 0.1, hi - 0.1, f"ρ = {rl:.2f} (all networks)", va="top", fontsize=6.5, color=SOFT)
axd.plot([], [], "o", color=PRE, ms=4.5, label="pre"); axd.plot([], [], "o", color=POST, ms=4.5, label="post")
axd.plot([], [], "o", color=SOFT, mfc="white", ms=4.5, label="not stimulated")
axd.set_xlabel("log T* (radial bottleneck, 20 m)"); axd.set_ylabel("log T$_{app}$(20 m) (m²/s)"); axd.legend(frameon=False, fontsize=6, loc="lower right")
axd.set_title("d  Around each test interval", loc="left", fontsize=8.5, fontweight="bold")
# e
A6 = pd.read_csv(f"{FIG}/perc6_summary_rowsAB.csv"); A6 = A6[A6.c == 1.0]
p = A6.pivot_table(index=["seed", "k"], columns="st", values=["logTapp", "PC"]); dx = (p[("PC", "post")] - p[("PC", "pre")]).values; dy = (p[("logTapp", "post")] - p[("logTapp", "pre")]).values
ok = np.isfinite(dx) & np.isfinite(dy); axe.scatter(dx[ok], dy[ok], s=3, color="#444444", alpha=0.35, lw=0, rasterized=True)
q = np.percentile(np.r_[dx[ok], dy[ok]], [1, 99]); axe.set_xlim(q[0] - 0.1, q[1] + 0.1); axe.set_ylim(q[0] - 0.1, q[1] + 0.1)
axe.plot(q, q, ls="--", color=GREY, lw=0.7); axe.axhline(0, color="#dddddd", lw=0.6, zorder=0); axe.axvline(0, color="#dddddd", lw=0.6, zorder=0)
axe.text(0.04, 0.95, f"ρ = {spearmanr(dx[ok], dy[ok])[0]:.2f}, n = {ok.sum()}", transform=axe.transAxes, va="top", fontsize=6.5, color=SOFT)
axe.set_xlabel("Δ log T* (radial bottleneck, 20 m)"); axe.set_ylabel("Δ log T$_{app}$(20 m)")
axe.set_title("e  Changes, any point (radial)", loc="left", fontsize=8.5, fontweight="bold")
for a_ in (axd, axe):
    for sp in a_.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    a_.tick_params(colors=SOFT, width=0.7)
fig.text(0.03, 0.005, f"a–c: {K_SRC.upper()} (on S3.1), network r{SEED}, view ±11 m (the 20 m circle lies outside the view); invasion percolation from {K_SRC.upper()} in network r{SEED} (network by rule: Δlog T*$_{{LR}}$ closest to the median; interval on the robust S3.1 element),\n"
         "until the cluster reaches 20 m; star = bottleneck = least transmissive invaded segment = radial T*. d: 17 test intervals, median over the 14 networks;\n"
         "T$_{app}$ = Thiem apparent transmissivity of steady radial flow to a 20 m circle (filled = stimulated). e: 17 intervals + 100 random points per network.\n"
         "Steady connectivity only: no link to the transient cross-hole data (see supplementary).", fontsize=5.6, color=SOFT)
for e in ("png", "pdf", "svg"): fig.savefig(f"{FIG}/cp_link_fig_11.{e}", dpi=300)
print("ok")
