"""fig_connectivity_seq_v1 (30 Dec 2026, DESCRIPTIVE; Bernard 15:45): evolution of inter-well connectivity through the stimulation
sequence (pre' then HS2, HS4, HS5, HS3, HS8, HS1) in the three networks with step states (27, 218, 199), from out/connectivity_seq_v1.json.
(a) median widest-path bottleneck log T over all pairs of packed intervals, band = quartiles; (b) share of interval pairs whose bottleneck
rose by > 0.1 log units against pre'; (c) field pairs whose model onset is earlier than pre' by > 0.1 log units, field value as a line;
(d) cumulative bridge length and locally opened length.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_connectivity_seq_v1.py -> figures_out/paper/fig_connectivity_seq_v1.png"""
import os, sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
D = json.load(open(os.path.join(EX, "out", "connectivity_seq_v1.json"), encoding="utf-8")); INK = ST.INK
NC = {"27": ("#1b9e77", "o", "-"), "218": ("#d95f02", "s", "--"), "199": ("#7570b3", "^", ":")}
ST.apply(); fig = ST.figure(183, 120)
lab = ["pre"] + [r["state"][6:] for r in D["networks"]["27"][1:]]; x = np.arange(len(lab))
def axis(ax, yl):
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=5.8); ax.set_ylabel(yl, fontsize=6.4); ax.tick_params(labelsize=5.8); ax.set_xlim(-0.3, len(x) - 0.7)
A = [ST.axes(fig, 16, 66, 70, 44), ST.axes(fig, 106, 66, 70, 44), ST.axes(fig, 16, 11, 70, 44), ST.axes(fig, 106, 11, 70, 44)]
for sd, (c, mk, ls) in NC.items():
    R = D["networks"][sd]; g = lambda k: np.array([r[k] for r in R])
    A[0].fill_between(x, g("q25"), g("q75"), color=c, alpha=0.12, lw=0); A[0].plot(x, g("median_logT"), ls=ls, marker=mk, ms=3, color=c, lw=1.1, label=f"network {sd}")
    A[1].plot(x, g("share_raised"), ls=ls, marker=mk, ms=3, color=c, lw=1.1)
    A[2].plot(x, g("n_field_pairs_earlier"), ls=ls, marker=mk, ms=3, color=c, lw=1.1)
    A[3].plot(x, g("bridge_len"), ls=ls, marker=mk, ms=3, color=c, lw=1.1); A[3].plot(x, g("opened_len"), ls=ls, marker=mk, ms=3, mfc="white", color=c, lw=0.8, alpha=0.8)
A[2].axhline(D["field_pairs_earlier"], color="#444444", lw=0.8, ls="-."); A[2].text(0, D["field_pairs_earlier"] + 0.8, f"field ({D['field_pairs_earlier']} pairs)", fontsize=5.6, color=INK, va="bottom")
axis(A[0], "inter-well bottleneck log₁₀ T\n(median, quartile band)"); axis(A[1], "share of interval pairs with\nbottleneck raised > 0.1 log"); axis(A[2], "field pairs with model onset\nearlier > 0.1 log"); axis(A[3], "length (m)")
A[1].set_ylim(0, 1); A[2].set_ylim(0, D["field_pairs_earlier"] + 6)
A[0].legend(fontsize=5.6, loc="upper left", handlelength=2.4)
from matplotlib.lines import Line2D
A[3].legend(handles=[Line2D([], [], color="#555555", marker="o", ms=3, lw=1.1, label="bridges (cumulative)"), Line2D([], [], color="#555555", marker="o", ms=3, mfc="white", lw=0.8, label="locally opened (vs pre')")], fontsize=5.6, loc="upper left")
for ax, l in zip(A, "abcd"): ST.letter(ax, l, dx_mm=-13)
fig.text(0.5, 0.997, "Evolution of inter-well connectivity through the stimulation sequence (v16u9, networks with step states)", ha="center", va="top", fontsize=7, color=INK)
# Shows: Connectivity evolution: line plots over the stimulation sequence (pre', HS2, HS4, HS5, HS3, HS8, HS1) for networks 27, 218 and 199: median inter-well bottleneck, share of raised pairs, model pairs with earlier onsets vs field, bridge and opened length.
# Methods:
# 1. Step states of the v16u9 reference: after each stimulation, the maximum of the GK9o2m increments of the stimulations so far (scen_v29_seq).
# 2. Bottleneck = smallest log T on the widest path between each pair of packed intervals (tie-robust maximum spanning tree, boreholes as conduits); median and quartiles over pairs.
# 3. Raised pair: bottleneck higher than in pre' by more than 0.1 log units.
# 4. Model onset earlier: field pairs whose model onset ratio pre'/step exceeds 0.1 log units (onsets floored at 20 s); field line = pairs with field dlog_ton > 0.1.
# 5. Bridge length: segments bridged so far; opened length: aperture rise > 0.1 log against pre', bridges excluded.
stem = os.path.join(ROOT, "figures_out", "paper", "fig_connectivity_seq_v1")
if os.environ.get("FIG_DEBUG"): print(ST.check(fig)); fig.savefig("/tmp/fig_connectivity_seq_v1.png", dpi=150)
else: ST.save(fig, stem)
plt.close(fig)
