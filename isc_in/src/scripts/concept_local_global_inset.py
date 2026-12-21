"""Single-panel concept figure (5 Dec 2026): network connectivity vs fraction of conductive fractures (percolation sketch), with two
insets showing the permeability history of each stimulated patch (HS8 tight S1.0, HS4 open S3.1; measured pre/post pulse tests,
transient level from the Sneddon opening as in concept_transient_k.py). Same colours and state markers in the main plot and insets.
Run from isc_in/src."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, ConnectionPatch
from matplotlib.lines import Line2D
INK, INK2 = "#222222", "#6b6b6b"; BLUE, ORNG, PURP = "#1f5fc9", "#d98c1f", "#7b5ea7"
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.linewidth": 1.0, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK})
K = pd.read_csv("data/theory_sneddon.csv", index_col=0); A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)
H = 6.0; logk = lambda b_um: np.log10((b_um * 1e-6) ** 3 / (12 * H))
P = {}
for hs, col, lab in (("HS8", BLUE, "tight patch (HS8, S1.0)"), ("HS4", ORNG, "open patch (HS4, S3.1)")):
    iv = K.loc[hs, "interval"]; b0 = A.loc[iv, "b0_um"]; db = A.loc[iv, "db_um"]
    P[hs] = dict(col=col, lab=lab, k0=logk(b0), k1=logk(b0 + db), kinj=logk(b0 + K.loc[hs, "w_C3_a5"]), kpk=logk(b0 + K.loc[hs, "w_peak_a5"]))
KC = -15.5                                         # schematic conductive threshold
SEG = [(0, 1.0, "pre"), (1.0, 2.3, "stim."), (2.3, 3.3, ""), (3.3, 4.6, "post")]
X_NAT, X_INJ, X_RES = 0.5, 1.9, 4.0

def history(hs):
    p = P[hs]; xs, ys = [], []
    x = np.linspace(0, 1.0, 50); xs += list(x); ys += list(p["k0"] + 0.04 * np.sin(9 * x + (hs == "HS4")))
    x = np.linspace(1.0, 2.3, 200); ramp = 1 / (1 + np.exp(-(x - 1.18) / 0.025)); y = p["k0"] + (p["kinj"] - p["k0"]) * ramp
    y += (1.0 if hs == "HS8" else 0.6) * (p["kpk"] - p["kinj"]) * np.exp(-((x - 1.32) / 0.05) ** 2) * ramp
    y += 0.05 * np.sin(40 * x) * ramp; xs += list(x); ys += list(y)
    x = np.linspace(2.3, 3.3, 120); xs += list(x); ys += list(p["k1"] + (p["kinj"] - p["k1"]) * np.exp(-(x - 2.3) / 0.12))
    x = np.linspace(3.3, 4.6, 40); xs += list(x); ys += list(np.full_like(x, p["k1"]))
    return np.array(xs), np.array(ys)

def draw_inset(a, hs):
    p = P[hs]; c = p["col"]
    a.axvspan(1.0, 2.3, color="#eef3fb", lw=0, zorder=0); a.axhspan(-18.6, KC, color="#f1f1f1", lw=0, zorder=0)
    for x0, x1, name in SEG:
        a.axvline(x1, c="0.86", lw=0.5, zorder=0)
        a.text((x0 + x1) / 2, 1.02, name, transform=a.get_xaxis_transform(), ha="center", va="bottom", fontsize=6.5, color=INK2)
    a.axhline(KC, c=INK, lw=0.7, ls=(0, (3, 2)), zorder=1)
    a.text(4.55, KC - 0.15, "k$_c$", ha="right", va="top", fontsize=8, color=INK)
    xs, ys = history(hs); a.plot(xs, ys, c=c, lw=1.9, zorder=3)
    a.scatter([X_NAT], [p["k0"]], s=40, marker="o", c="white", edgecolor=c, lw=1.6, zorder=5)
    a.scatter([X_INJ], [p["kinj"]], s=50, marker="v", c="white", edgecolor=c, lw=1.6, zorder=5)
    a.scatter([X_RES], [p["k1"]], s=40, marker="o", c=c, edgecolor="white", lw=0.6, zorder=5)
    rng = np.random.default_rng(3 if hs == "HS8" else 5)   # seismicity during injection, schematic, along the inset floor
    xe = np.concatenate([rng.uniform(1.15, 2.3, 200), 2.3 + rng.exponential(0.07, 30)])
    h, e = np.histogram(xe, bins=np.linspace(0, 4.6, 70)); top = -18.6 + 0.9 * h / h.max()
    a.bar(e[:-1], top + 18.6, width=np.diff(e), bottom=-18.6, align="edge", color=PURP, alpha=0.55, lw=0, zorder=1)
    a.set_xlim(0, 4.6); a.set_ylim(-18.6, -9.8); a.set_xticks([]); a.set_yticks([])
    a.set_ylabel("log k", fontsize=8, labelpad=1); a.set_xlabel("time →", fontsize=7.5, labelpad=1, loc="right")
    for sp in a.spines.values(): sp.set_visible(True); sp.set_linewidth(1.0); sp.set_color("#4a4a4a")
    a.patch.set_facecolor("white"); a.patch.set_alpha(1.0)

fig, bx = plt.subplots(figsize=(5.0, 4.6))
fig.subplots_adjust(left=0.07, right=0.985, top=0.975, bottom=0.19)
PC = 0.5; q = np.linspace(0.3, 1.0, 3000)
Ps = np.clip((q - PC) / (1 - PC), 0, None) ** 0.25
W = 0.012; g = np.exp(-0.5 * ((q[:, None] - q[None, :]) / W) ** 2); g /= g.sum(1, keepdims=True); Pc = g @ Ps
f = lambda x: float(np.interp(x, q, Pc))
bx.axvspan(0.3, PC, color="#f1f1f1", lw=0, zorder=0)
for y0_, y1_ in ((0.0, 0.53), (0.99, 1.0)): bx.axvline(PC, ymin=y0_, ymax=y1_, c=INK2, lw=0.8, ls=(0, (3, 2)))
bx.text(PC - 0.006, 0.13, "threshold p$_c$", ha="right", va="bottom", fontsize=9.5, color=INK2)
bx.text(0.31, 0.02, "disconnected", ha="left", va="bottom", fontsize=9.5, color=INK2)
bx.plot(q, Pc, c=INK, lw=3.4, zorder=2)
TR = {"HS8": (BLUE, (0.485, 0.80, 0.645)), "HS4": (ORNG, (0.86, 0.95, 0.885))}
PTS = {}
for hs, (col, (q0, q1, q2)) in TR.items():
    pts = [(x, f(x)) for x in (q0, q1, q2)]; PTS[hs] = pts
    bx.add_patch(FancyArrowPatch(pts[0], pts[1], arrowstyle="-|>", mutation_scale=12, lw=1.6, color=col, connectionstyle="arc3,rad=-0.25", zorder=4, shrinkA=5, shrinkB=6))
    bx.add_patch(FancyArrowPatch(pts[1], pts[2], arrowstyle="-|>", mutation_scale=12, lw=1.6, ls=(0, (4, 2)), color=col, connectionstyle="arc3,rad=-0.45", zorder=4, shrinkA=6, shrinkB=5))
    for (x, y), mk, fc, s in zip(pts, ("o", "v", "o"), ("white", "white", col), (60, 70, 60)):
        bx.scatter(x, y, marker=mk, s=s, c=fc, edgecolor=col, lw=1.6, zorder=5)
for (x, y), t_, dx_, dy_, ha_ in zip(PTS["HS8"], ("natural", "during\nstimulation", "after"), (0.012, -0.012, -0.016), (-0.005, 0.045, 0.05), ("left", "right", "right")):
    bx.text(x + dx_, y + dy_, t_, color=BLUE, fontsize=9, ha=ha_, va="center")
bx.set_xlim(0.3, 1.0); bx.set_ylim(-0.05, 1.3); bx.set_xticks([PC]); bx.set_xticklabels(["p$_c$"], fontsize=10); bx.set_yticks([])
bx.set_xlabel("fraction of fractures above k$_c$, p", fontsize=10.5)
bx.set_ylabel("network connectivity", fontsize=10.5)
for sp in bx.spines.values(): sp.set_visible(True); sp.set_linewidth(1.2); sp.set_color("#4a4a4a")

# insets: open patch upper left (over the disconnected region), tight patch lower right (below the curve)
ia = bx.inset_axes([0.075, 0.555, 0.2, 0.29]); draw_inset(ia, "HS4")
ib = bx.inset_axes([0.765, 0.075, 0.2, 0.29]); draw_inset(ib, "HS8")
ia.set_title("open patch\n(HS4, S3.1)", loc="left", fontsize=8.5, color=ORNG, fontweight="bold", pad=11)
ib.set_title("tight patch\n(HS8, S1.0)", loc="left", fontsize=8.5, color=BLUE, fontweight="bold", pad=11)
bx.text(0.545, 0.15, "crosses p$_c$:\nnew links persist", fontsize=9.5, color=BLUE, ha="left", va="center")
bx.text(0.89, 1.04, "on the backbone:\nsmall change", fontsize=9.5, color=ORNG, ha="center", va="bottom")
# link each inset to its trajectory (residual state)
for hs, inset, xy_in in (("HS4", ia, (1.0, 0.55)), ("HS8", ib, (0.0, 1.0))):
    con = ConnectionPatch(xyA=xy_in, coordsA=inset.transAxes, xyB=PTS[hs][2], coordsB=bx.transData, color=P[hs]["col"], lw=1.0, ls=(0, (3, 2)), alpha=0.9, zorder=1)
    fig.add_artist(con)
leg = [Line2D([], [], ls="", marker="o", ms=6, mfc="white", mec=INK, mew=1.3), Line2D([], [], ls="", marker="v", ms=6.5, mfc="white", mec=INK, mew=1.3),
       Line2D([], [], ls="", marker="o", ms=6, mfc=INK, mec=INK), Line2D([], [], c=PURP, lw=5, alpha=0.75), Line2D([], [], c=INK, lw=0.8, ls=(0, (3, 2)))]
fig.legend(leg, ["natural state", "during stimulation", "after stimulation (residual)", "seismicity", "conductive threshold k$_c$"],
           loc="lower center", ncol=3, fontsize=7.6, frameon=False, bbox_to_anchor=(0.53, -0.005), handlelength=1.4, columnspacing=1.0)
for e in ("png", "pdf"): fig.savefig(f"/home/claude/audited/figures_out/concept_local_global_inset.{e}", dpi=300)
