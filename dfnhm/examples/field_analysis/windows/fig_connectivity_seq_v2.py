"""fig_connectivity_seq_v2 (30 Dec 2026, DESCRIPTIVE; Bernard 15:57) = fig_connectivity_seq_v1 with the field surveys: evolution of
connectivity from the pre-stimulation survey through the six stimulations to the post-stimulation survey of March 2017.
Top row, like-for-like cross-hole metrics on the same 146 pairs (out/connectivity_seq_v2.json): (a) responding pairs, (b) median
cross-hole log T (Theis), (c) median log onset time; field at the two surveys (black diamonds), model networks 27, 218, 199 at each
step. The model's state after HS1 is the state matched to the March survey (no model state in between): drawn again at the survey
position with a dotted connector. Bottom row, model only (as v1): (d) median inter-well bottleneck log T, (e) share of interval pairs with
bottleneck raised > 0.1 log, (f) cumulative bridge and locally opened length.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_connectivity_seq_v2.py -> figures_out/paper/fig_connectivity_seq_v2.png"""
import os, sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
D = json.load(open(os.path.join(EX, "out", "connectivity_seq_v2.json"), encoding="utf-8")); INK = ST.INK
NC = {"27": ("#1b9e77", "o", "-"), "218": ("#d95f02", "s", "--"), "199": ("#7570b3", "^", ":")}
ST.apply(); fig = ST.figure(183, 128)
steps = [r["state"][6:] for r in D["model"]["27"][1:]]; lab = ["pre\nsurvey"] + steps + ["Mar 2017\nsurvey"]; x = np.r_[-0.5, np.arange(1, len(steps) + 1), len(steps) + 1.7]
def axis(ax, yl, top):
    ax.set_xticks(x if top else x[:-1]); ax.set_xticklabels(lab if top else ["pre"] + steps, fontsize=5.4); ax.set_ylabel(yl, fontsize=6.2); ax.tick_params(labelsize=5.6)
    ax.set_xlim(-0.9, x[-1] + 0.5 if top else x[-2] + 0.4)
W_, H_ = 43, 40; XS = [14, 73, 132]; A = [ST.axes(fig, xx, 76, W_, H_) for xx in XS] + [ST.axes(fig, xx, 14, W_, H_) for xx in XS]
for k, key in enumerate(("n_resp", "median_logT", "median_log_ton")):
    ax = A[k]
    for sd, (c, mk, ls) in NC.items():
        v = np.array([r[key] if r[key] is not None else np.nan for r in D["model"][sd]], float)
        ax.plot(x[:-1], v, ls=ls, marker=mk, ms=2.8, color=c, lw=1.0); ax.plot([x[-2], x[-1]], [v[-1], v[-1]], ls=":", color=c, lw=0.8); ax.plot(x[-1], v[-1], marker=mk, ms=2.8, color=c, ls="")
    f0, f1 = D["field"]["pre"][key], D["field"]["post"][key]
    ax.plot([x[0], x[-1]], [f0, f1], ls="", marker="D", ms=4, mfc="black", mec="white", mew=0.5, zorder=6)
    ax.annotate("", xy=(x[-1] - 0.15, f1), xytext=(x[0] + 0.15, f0), arrowprops=dict(arrowstyle="->", color="#444444", lw=0.6, ls="--"), zorder=5)
axis(A[0], "responding pairs\n(of 146)", True); axis(A[1], "median cross-hole\nlog₁₀ T (Theis)", True); axis(A[2], "median log₁₀ onset (s)", True)
A[0].legend(handles=[Line2D([], [], ls="", marker="D", ms=4, mfc="black", mec="white", label="field survey")] + [Line2D([], [], color=c, ls=ls, marker=mk, ms=2.8, lw=1.0, label=f"model {sd}") for sd, (c, mk, ls) in NC.items()],
            fontsize=5.4, loc="lower right", handlelength=2.2)
M1 = D["model_only_v1"]
for sd, (c, mk, ls) in NC.items():
    g = lambda kk: np.array([r[kk] for r in M1[sd]])
    A[3].fill_between(x[:-1], g("q25"), g("q75"), color=c, alpha=0.12, lw=0); A[3].plot(x[:-1], g("median_logT"), ls=ls, marker=mk, ms=2.8, color=c, lw=1.0)
    A[4].plot(x[:-1], g("share_raised"), ls=ls, marker=mk, ms=2.8, color=c, lw=1.0)
    A[5].plot(x[:-1], g("bridge_len"), ls=ls, marker=mk, ms=2.8, color=c, lw=1.0); A[5].plot(x[:-1], g("opened_len"), ls=ls, marker=mk, ms=2.8, mfc="white", color=c, lw=0.7, alpha=0.8)
axis(A[3], "model inter-well bottleneck\nlog₁₀ T (median, quartiles)", False); axis(A[4], "model: share of pairs with\nbottleneck raised > 0.1 log", False); axis(A[5], "model length (m)", False); A[4].set_ylim(0, 1)
A[5].legend(handles=[Line2D([], [], color="#555555", marker="o", ms=2.8, lw=1.0, label="bridges"), Line2D([], [], color="#555555", marker="o", ms=2.8, mfc="white", lw=0.7, label="locally opened")], fontsize=5.4, loc="upper left")
for ax, l in zip(A, "abcdef"): ST.letter(ax, l, dx_mm=-12)
fig.text(0.5, 0.997, "Connectivity from the pre-stimulation survey to the March 2017 post-stimulation survey: field and model (v16u9)", ha="center", va="top", fontsize=7, color=INK)
fig.text(0.5, 64 / 128, "model only: how the connectivity changes inside the network", ha="center", va="center", fontsize=6.2, color=INK, style="italic")
# Shows: Connectivity evolution: top, responding pairs, median cross-hole log T and median onset for the field surveys and model networks 27, 218, 199 per stimulation; bottom, model-only bottleneck, raised-pair share and bridge/opened length.
# Methods:
# 1. Same 146 field pairs (determinable pre and post) for field and model; field metrics from the pre and March 2017 post-stimulation repeat cross-hole tests.
# 2. Model step states: maximum of the GK9o2m increments of the stimulations so far; the last step is the state matched to the March survey and is drawn again there.
# 3. Cross-hole log T: Theis fits in the field windows, medians over responding pairs with a fit; onsets floored at 20 s.
# 4. Model-only rows: widest-path bottleneck between all 136 pairs of packed intervals (tie-robust maximum spanning tree), raised = > 0.1 log above pre'.
# 5. Bridges: segments bridged so far; opened: aperture rise > 0.1 log against pre', bridges excluded.
stem = os.path.join(ROOT, "figures_out", "paper", "fig_connectivity_seq_v2")
if os.environ.get("FIG_DEBUG"): print(ST.check(fig)); fig.savefig("/tmp/fig_connectivity_seq_v2.png", dpi=150)
else: ST.save(fig, stem)
plt.close(fig)
