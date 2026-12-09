"""Figure PERC4 invasion percolation (descriptive, from frozen PERC4 rows; IP rerun only to draw the invaded cluster).
Showcase rule (stated before drawing): interval inj1p4 (S3.1); among networks where its binding constriction relocated,
the one whose change in r_b is closest to the median change -> seed 32.
(a,b) invaded cluster to 25 m, PRE/POST; (c) invaded radius vs invasion level; (d) ECDF of r_b, all intervals and S3.1;
(e) r_b PRE -> POST by structure (S3.2 greyed: unstable INV1 estimate). -> figures_out/perc4_ip_fig.{png,pdf,svg}"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from perc4_radial_theory import invasion_from, STRUCT
FIG = os.path.join(HERE, "figures_out"); SEED, K = 32, "inj1p4"
for e in ("png", "pdf", "svg"):
    assert not os.path.exists(f"{FIG}/perc4_ip_fig_3.{e}")
D = pd.read_csv(f"{FIG}/perc4_summary_rows.csv"); D25 = D[D.R == 25]
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
GREY = "#8a8a8a"; SOFT = "#555555"; PRE = "#2a6fb0"; POST = "#d9771c"; RED = "#c8443a"

import inv1_core as I; I.configure(); import adjoint_loc_v1 as J
fw = I.Forward(SEED); net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(X)
o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
x1, x2 = J.load_state(SEED); ne = I.NE; s = int(net.wells[K]); d = np.hypot(*(X - X[s]).T); segs = np.stack([X[si], X[sj]], 1)
res = {}
for st in ("pre", "post"):
    mT = x1[:ne] + (x2[:ne] if st == "post" else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == "post" else 0)
    b, _ = fw.properties(mT, mS, x1[2 * ne]); Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
    Tq, rq, sq = invasion_from(n, ptr, a_to, Tlog[a_seg], a_seg, s, d)
    jR = np.flatnonzero(rq >= 25)[0]; jb = int(np.argmin(Tq[:jR + 1]))
    row = D25[(D25.seed == SEED) & (D25.st == st) & (D25.k == K)].iloc[0]
    assert int(sq[jb]) == int(row.bseg), "IP rerun differs from frozen PERC4"
    res[st] = dict(T=Tq[:jR + 1], r=rq[:jR + 1], seg=sq[:jR + 1], b=int(sq[jb]), Tb=float(Tq[jb]))

fig = plt.figure(figsize=(7.2, 5.9))
axa = fig.add_axes([0.05, 0.52, 0.28, 0.40]); axb = fig.add_axes([0.36, 0.52, 0.28, 0.40]); axc = fig.add_axes([0.73, 0.56, 0.25, 0.34])
axd = fig.add_axes([0.07, 0.17, 0.25, 0.27]); axe = fig.add_axes([0.39, 0.17, 0.34, 0.27]); axf = fig.add_axes([0.80, 0.17, 0.18, 0.27])
W = 30
for ax, st, col, ttl in ((axa, "pre", PRE, "a  Before stimulation"), (axb, "post", POST, "b  After stimulation")):
    ax.add_collection(LineCollection(segs, colors="#dcdcdc", lw=0.35))
    ax.add_collection(LineCollection(segs[res[st]["seg"]], colors=col, lw=1.3))
    bs = res[st]["b"]; ax.add_collection(LineCollection(segs[[bs]], colors=RED, lw=3.5, zorder=6))
    mb = segs[bs].mean(0); ax.plot(*mb, marker="*", ms=11, color=RED, mec="white", mew=0.6, zorder=7)
    ax.add_patch(plt.Circle(X[s], 25, fill=False, ls="--", lw=0.8, color=GREY))
    ax.plot(*X[s], "v", ms=7, color="black", zorder=8)
    ax.set_xlim(X[s][0] - W, X[s][0] + W); ax.set_ylim(X[s][1] - W, X[s][1] + W); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(ttl, loc="left", fontsize=8.5, fontweight="bold")
    ax.text(0.02, 0.02, f"binding constriction: r = {np.hypot(*(mb - X[s])):.1f} m, log T = {res[st]['Tb']:.1f}", transform=ax.transAxes,
            fontsize=6.3, color=SOFT, bbox=dict(fc="white", ec="none", pad=1))
    for sp in ax.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
axa.text(0.02, 0.97, f"{K.upper()} on S3.1 (network r{SEED})\ndashed: R = 25 m", transform=axa.transAxes, va="top", fontsize=6.3, color=SOFT,
         bbox=dict(fc="white", ec="none", pad=1))
for st, col in (("pre", PRE), ("post", POST)):
    lvl = np.minimum.accumulate(res[st]["T"]); axc.step(lvl, res[st]["r"], where="post", color=col, lw=1.4, label=st)
    axc.plot(res[st]["Tb"], 25, "*", color=RED, ms=9, mec="white", mew=0.5)
axc.axhline(25, color=GREY, lw=0.7, ls="--"); axc.invert_xaxis(); axc.set_ylim(0, 27)
axc.set_xlabel("invasion level (running min log T)"); axc.set_ylabel("invaded radius (m)")
axc.set_title("c  Invasion staircase", loc="left", fontsize=8.5, fontweight="bold"); axc.legend(frameon=False, fontsize=6.5, loc="center left")
# d ECDF
for st, col in (("pre", PRE), ("post", POST)):
    v = np.sort(D25[D25.st == st].rb.values); axd.plot(v, np.arange(1, len(v) + 1) / len(v), color=col, lw=1.6, label=f"all intervals, {st}")
    v = np.sort(D25[(D25.st == st) & (D25.k.map(STRUCT) == "S3.1")].rb.values); axd.plot(v, np.arange(1, len(v) + 1) / len(v), color=col, lw=1.0, ls="--", label=f"S3.1, {st}")
axd.axvline(5, color=GREY, lw=0.7, ls=":"); axd.set_xlim(0, 25); axd.set_ylim(0, 1.02)
axd.set_xlabel("constriction distance r$_b$ (m)"); axd.set_ylabel("cumulative fraction")
axd.set_title("d  Near-borehole constrictions*", loc="left", fontsize=8.5, fontweight="bold"); axd.legend(frameon=False, fontsize=6.3, loc="lower right")
# e by structure
order = ["S1.0", "S1.1", "S1.2", "S1.3", "S3.1", "S3.2", "none"]
for i, sname in enumerate(order):
    m = D25.k.map(STRUCT) == sname
    a = D25[m & (D25.st == "pre")].rb.median(); b_ = D25[m & (D25.st == "post")].rb.median()
    piv = D25[m].pivot_table(index=["seed", "k"], columns="st", values="bseg"); rel = float((piv["pre"] != piv["post"]).mean())
    c = "#b0b0b0" if sname == "S3.2" else ("black" if sname == "S3.1" else SOFT)
    axe.annotate("", xy=(i, b_), xytext=(i, a), arrowprops=dict(arrowstyle="-|>", color=c, lw=1.4 if sname == "S3.1" else 0.9, mutation_scale=8))
    axe.plot(i, a, "o", ms=4, color=PRE); axe.plot(i, b_, "o", ms=4, color=POST)
    axe.text(i, -0.9, f"{rel:.0%}", ha="center", fontsize=6.3, color=c)
axe.text(-0.6, -0.9, "moved:", ha="right", fontsize=6.3, color=SOFT)
axe.set_xticks(range(len(order))); axe.set_xticklabels([o_ + ("\n(unstable)" if o_ == "S3.2" else "") for o_ in order], fontsize=6.8)
axe.set_ylim(-1.6, 10); axe.set_ylabel("median r$_b$ (m)"); axe.set_xlim(-0.8, len(order) - 0.4)
axe.set_title("e  By structure (injection intervals)", loc="left", fontsize=8.5, fontweight="bold")
P5 = pd.read_csv(f"{FIG}/perc5_summary_rows.csv"); cls = ["INJ", "OBS", "RND-core", "RND-other"]; lab_ = ["injection", "observation\n(control)", "random\ncore", "random\nother"]
rng = np.random.default_rng(42); sd = P5.seed.unique()
for i, c_ in enumerate(cls):
    q = P5[P5.cls == c_]; f0 = q.reloc.mean(); bs = []
    for _ in range(2000):
        ss = rng.choice(sd, len(sd), replace=True); bs.append(pd.concat([q[q.seed == s_] for s_ in ss]).reloc.mean())
    lo, hi = np.percentile(bs, [2.5, 97.5])
    axf.errorbar(i, f0, yerr=[[f0 - lo], [hi - f0]], fmt="o", color="black" if c_ == "INJ" else SOFT, ms=4, capsize=2, lw=0.9)
axf.set_xticks(range(4)); axf.set_xticklabels(lab_, fontsize=6, rotation=0); axf.set_ylim(0, 1); axf.set_xlim(-0.5, 3.5)
axf.set_ylabel("fraction relocated"); axf.set_title("f  Control", loc="left", fontsize=8.5, fontweight="bold")
for ax in (axc, axd, axe, axf):
    for sp in ax.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    ax.tick_params(colors=SOFT, width=0.7)
fig.text(0.05, 0.005, "Invasion percolation from each injection interval (most transmissive perimeter segment first) until the cluster reaches 25 m;\n"
         "binding constriction = least transmissive invaded segment\n(identical to the widest-path bottleneck, 1400/1400 cases). "
         f"14 calibrated INV1 networks, 10 intervals.\nShowcase r{SEED} chosen by rule (median relocation among relocated {K.upper()} cases). "
         "*About 60 % of binding constrictions lie on the fracture hosting the interval;\ninterval fractures are conditioned to packer-test T. f: PERC5, network-bootstrap 95 % CI; relocation is not specific to injection intervals.", fontsize=5.8, color=SOFT)
for e in ("png", "pdf", "svg"):
    fig.savefig(f"{FIG}/perc4_ip_fig_3.{e}", dpi=300)
print("ok")
