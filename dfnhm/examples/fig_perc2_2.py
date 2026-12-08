"""Figure PERC2 (from frozen outputs): (a) dilution spanning curves of the stochastic network, (b) LR flow backbone pre vs post
(one realisation), (c) critical-path check K_eff vs T*_LR. -> figures_out/perc2_fig.{png,pdf,svg} (new names)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
FIG = os.path.join(HERE, "figures_out"); SEED = int(os.environ.get("SEED", 35))
for e in ("png", "pdf", "svg"):
    assert not os.path.exists(f"{FIG}/perc2_fig_2.{e}")
D = json.load(open(f"{FIG}/perc2_summary.json")); R = D["per_realisation"]
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
GREY = "#8a8a8a"; SOFT = "#555555"; PRE = "#2a6fb0"; POST = "#d9771c"; BOTH = "#222222"

fig = plt.figure(figsize=(7.2, 3.2))
axa = fig.add_axes([0.07, 0.2, 0.25, 0.62]); axb = fig.add_axes([0.37, 0.14, 0.26, 0.70]); axc = fig.add_axes([0.735, 0.2, 0.25, 0.62])

# (a) spanning probability vs p/p_c (Bour-Davy of the stochastic population scaled by f)
F = np.round(np.arange(0.20, 1.0001, 0.05), 2)
for s, r in R.items():
    x = F * r["G1"]["stochastic"]; axa.plot(x, r["S"], color=PRE, lw=0.8, alpha=0.45)
    axa.plot(x[-1], r["S"][-1], "o", ms=3.5, mfc="white", mec=BOTH, mew=0.8, zorder=5)
axa.axvline(1.0, color=GREY, lw=0.8, ls="--"); axa.axhline(0.5, color=GREY, lw=0.6, ls=":")
axa.text(0.18, 0.93, "open circles: actual\nnetworks (f = 1)", fontsize=6.5, color=SOFT, va="top")
axa.set_xlim(0.15, 1.3); axa.set_ylim(-0.03, 1.05)
axa.set_xlabel("p/p$_c$ (stochastic fractures, diluted)"); axa.set_ylabel("spanning probability (mean LR, TB)")
axa.set_title("a  Background at threshold", loc="left", fontsize=8.5, fontweight="bold")

# (b) backbone map, one realisation
import inv1_core as I; I.configure()
fw = I.Forward(SEED); net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
Z = np.load(os.path.join(HERE, "out", "perc2", f"perc2_r{SEED}.npz")); mm = Z["mm"]; a, b = Z["B90_pre_LR"], Z["B90_post_LR"]
segs = np.stack([X[si], X[sj]], 1)
axb.add_collection(LineCollection(segs[mm], colors="#d4d4d4", lw=0.35))
for m, c, lw, lab in ((a & ~b, PRE, 1.4, "pre only"), (b & ~a, POST, 1.4, "post only"), (a & b, BOTH, 1.6, "both")):
    axb.add_collection(LineCollection(segs[m], colors=c, lw=lw, label=lab))
axb.set_xlim(0, 80); axb.set_ylim(0, 80); axb.set_aspect("equal"); axb.set_xticks([]); axb.set_yticks([])
axb.text(2, 2, f"pre/post overlap J = {R[str(SEED)]['J_LR']:.2f}", ha="left", va="bottom", fontsize=6.5, color=SOFT, bbox=dict(fc="white", ec="none", pad=1.5), zorder=10)
axb.text(-2, 40, "h = 1", rotation=90, va="center", ha="right", fontsize=6.5, color=SOFT)
axb.text(82, 40, "h = 0", rotation=90, va="center", ha="left", fontsize=6.5, color=SOFT)
axb.legend(frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.5, -0.13), ncol=3, handlelength=1.2)
axb.set_title(f"b  LR flow backbone (r{SEED})", loc="left", fontsize=8.5, fontweight="bold")

# (c) critical path
T0 = np.array([r["pre"]["logTstar_LR"] for r in R.values()]); K0 = np.array([r["pre"]["logK_LR"] for r in R.values()])
T1 = np.array([r["post"]["logTstar_LR"] for r in R.values()]); K1 = np.array([r["post"]["logK_LR"] for r in R.values()])
for i in range(len(T0)):
    axc.annotate("", xy=(T1[i], K1[i]), xytext=(T0[i], K0[i]), arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.6, mutation_scale=6))
axc.plot(T0, K0, "o", ms=4, color=PRE, label="pre"); axc.plot(T1, K1, "o", ms=4, color=POST, label="post")
lo, hi = min(T0.min(), T1.min(), K0.min(), K1.min()) - 0.3, max(T0.max(), T1.max(), K0.max(), K1.max()) + 0.3
axc.plot([lo, hi], [lo, hi], color=GREY, lw=0.7, ls="--"); axc.text(hi - 0.1, hi - 0.35, "1:1", ha="right", fontsize=6.5, color=SOFT)
axc.set_xlim(lo, hi); axc.set_ylim(lo, hi); axc.set_aspect("equal")
from scipy.stats import spearmanr
axc.text(lo + 0.1, hi - 0.1, f"ρ = {spearmanr(K0, T0)[0]:.2f} (pre)\nρ(Δ) = {spearmanr(K1 - K0, T1 - T0)[0]:.2f}", va="top", fontsize=6.5, color=SOFT)
axc.legend(frameon=False, fontsize=6.5, loc="lower right")
axc.set_xlabel("log$_{10}$ T*$_{LR}$ (critical-path bottleneck)"); axc.set_ylabel("log$_{10}$ K$_{eff,LR}$")
axc.set_title("c  Critical path sets K$_{eff}$", loc="left", fontsize=8.5, fontweight="bold")
for ax in (axa, axc):
    for sp in ax.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    ax.tick_params(colors=SOFT, width=0.7)
for sp in axb.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
fig.text(0.07, 0.01, "14 calibrated INV1 networks; no tunnel or wells, faces of the 80 m box. a: random dilution of stochastic fractures (cores removed), 40 draws per f.\n"
         "b: segments carrying 90 % of Σ|q|l, unit head drop left→right. c: arrows pre→post; K$_{eff}$ = flow per unit head (m$^2$/s).", fontsize=5.8, color=SOFT)
for e in ("png", "pdf", "svg"):
    fig.savefig(f"{FIG}/perc2_fig_2.{e}", dpi=300)
print("ok")
