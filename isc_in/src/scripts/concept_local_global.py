"""Two-panel concept figure (5 Dec 2026): local permeability dynamics of stimulated fault patches (a) linked to network-scale connectivity (b).
a. time series of patch permeability (HS8 tight S1.0 patch, HS4 open S3.1 patch; measured pre/post pulse tests, transient level from the
   Sneddon opening as in concept_transient_k.py), seismicity strip, schematic conductive threshold k_c.
b. percolation sketch: connectivity vs fraction p of fractures above the conductive threshold; same states and colours as in a.
Run from isc_in/src."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from matplotlib.lines import Line2D
INK, INK2 = "#222222", "#6b6b6b"; BLUE, ORNG, PURP = "#1f5fc9", "#d98c1f", "#7b5ea7"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK})
K = pd.read_csv("data/theory_sneddon.csv", index_col=0); A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)
H = 6.0; logk = lambda b_um: np.log10((b_um * 1e-6) ** 3 / (12 * H))
P = {}
for hs, col, lab in (("HS8", BLUE, "tight patch (HS8, S1.0)"), ("HS4", ORNG, "open patch (HS4, S3.1)")):
    iv = K.loc[hs, "interval"]; b0 = A.loc[iv, "b0_um"]; db = A.loc[iv, "db_um"]
    P[hs] = dict(col=col, lab=lab, k0=logk(b0), k1=logk(b0 + db), kinj=logk(b0 + K.loc[hs, "w_C3_a5"]), kpk=logk(b0 + K.loc[hs, "w_peak_a5"]))
KC = -15.5                                   # schematic conductive threshold (between the two natural states)
SEG = [(0, 1.0, "natural state", "months–years"), (1.0, 2.3, "stimulation", "hours"), (2.3, 3.3, "shut-in", "hours–days"),
       (3.3, 4.4, "residual", "days–weeks"), (4.4, 6.2, "long term", "months–decades")]
X_NAT, X_RES = 0.75, 3.95; X_INJ = {"HS8": 1.75, "HS4": 2.1}       # where the three states are marked in a

fig = plt.figure(figsize=(7.2, 7.6))
gs = fig.add_gridspec(4, 1, height_ratios=[3.6, 0.8, 0.55, 3.8], hspace=0.08, left=0.1, right=0.97, top=0.935, bottom=0.1)
ax = fig.add_subplot(gs[0]); sx = fig.add_subplot(gs[1], sharex=ax)
gb = gs[3].subgridspec(1, 3, width_ratios=[0.08, 1, 0.08]); bx = fig.add_subplot(gb[0, 1])

# ---------------- a. local permeability through time ----------------
for x0, x1, name, tsc in SEG:
    for a_ in (ax, sx): a_.axvline(x1, c="0.87", lw=0.6, zorder=0)
    ax.text((x0 + x1) / 2, -9.95, name, ha="center", va="bottom", fontsize=7, color=INK, fontweight="bold")
    ax.text((x0 + x1) / 2, -10.3, tsc, ha="center", va="bottom", fontsize=6, color=INK2)
ax.axvspan(1.0, 2.3, color="#f3f6fb", lw=0, zorder=0)
ax.axhspan(-17.8, KC, color="#f4f4f4", lw=0, zorder=0)
ax.axhline(KC, c=INK, lw=0.8, ls=(0, (4, 2)), zorder=1)
ax.text(0.06, KC + 0.1, "conductive threshold k$_c$ (schematic)", ha="left", va="bottom", fontsize=6.2, color=INK, zorder=6, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6))
ax.text(0.06, KC - 0.12, "below k$_c$: not counted in p", ha="left", va="top", fontsize=5.8, color=INK2)
for hs, p in P.items():
    xs, ys = [], []
    x = np.linspace(0, 1.0, 60); xs += list(x); ys += list(p["k0"] + 0.04 * np.sin(9 * x + (hs == "HS4")))
    x = np.linspace(1.0, 2.3, 200); ramp = 1 / (1 + np.exp(-(x - 1.18) / 0.025)); y = p["k0"] + (p["kinj"] - p["k0"]) * ramp
    y += (1.0 if hs == "HS8" else 0.6) * (p["kpk"] - p["kinj"]) * np.exp(-((x - 1.32) / 0.05) ** 2) * ramp
    y += 0.05 * np.sin(40 * x) * ramp; xs += list(x); ys += list(y)
    x = np.linspace(2.3, 3.3, 120); xs += list(x); ys += list(p["k1"] + (p["kinj"] - p["k1"]) * np.exp(-(x - 2.3) / 0.12))
    x = np.linspace(3.3, 4.4, 40); xs += list(x); ys += list(np.full_like(x, p["k1"]))
    ax.plot(xs, ys, c=p["col"], lw=1.6, zorder=3)
    x = np.linspace(4.4, 6.2, 80)
    ax.plot(x, np.full_like(x, p["k1"]), c=p["col"], lw=1.1, ls=(0, (4, 2)), zorder=2)
    ax.plot(x, p["k1"] - (p["k1"] - p["k0"]) * 0.75 * (1 - np.exp(-(x - 4.4) / 0.8)), c=p["col"], lw=1.1, ls=(0, (1, 1.5)), zorder=2)
    ax.scatter([X_NAT], [p["k0"]], s=40, marker="o", c="white", edgecolor=p["col"], lw=1.5, zorder=5)
    ax.scatter([X_INJ[hs]], [p["kinj"]], s=48, marker="v", c="white", edgecolor=p["col"], lw=1.5, zorder=5)
    ax.scatter([X_RES], [p["k1"]], s=40, marker="o", c=p["col"], edgecolor="white", lw=0.6, zorder=5)
pk, p4 = P["HS8"], P["HS4"]
ax.annotate("crosses k$_c$\nand stays above", xy=(3.7, pk["k1"]), xytext=(3.45, -16.55), fontsize=6.3, color=BLUE,
            arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6))
ax.text(0.06, p4["k0"] + 0.25, "already above k$_c$", fontsize=6.3, color=ORNG)
ax.text(1.38, -10.95, "breakdown (S1)", fontsize=6, color=INK2)
ax.text(1.55, -11.75, "lift-off caps net pressure", fontsize=6, color=INK2)
ax.text(2.42, -12.65, "most opening recovered\n(reversible strain ≈ 80–99 %)", fontsize=6, color=INK)
ax.text(4.5, pk["k1"] + 0.2, "persistent", fontsize=6, color=INK2)
ax.text(5.3, -17.0, "healing / sealing\n(not measured)", fontsize=6, color=INK2)
ax.text(5.3, -12.4, "?", fontsize=17, color="0.75", ha="center", va="center")
ax.set_ylabel(r"log permeability of the patch (m$^2$)"); ax.set_ylim(-17.8, -9.9); ax.set_xlim(0, 6.2)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
fig.text(0.1, 0.985, "a.  Local: permeability of stimulated fault patches through time", ha="left", va="top", fontsize=8.5, fontweight="bold")
rng = np.random.default_rng(3)
xe = np.concatenate([rng.uniform(1.15, 2.3, 260), 2.3 + rng.exponential(0.07, 40)])
sx.hist(xe, bins=np.linspace(0, 6.2, 125), color=PURP, edgecolor="none")
sx.set_yticks([]); sx.set_ylabel("seismicity\nrate", fontsize=6.5)
sx.text(3.35, 0.55, "seismicity stops; permeability change persists", transform=sx.get_xaxis_transform(), fontsize=6.3, color=INK)
sx.set_xticks([]); sx.set_xlabel("time (segmented, not to scale)", fontsize=7)
for sp in ("top", "right"): sx.spines[sp].set_visible(False)

# ---------------- b. network connectivity ----------------
PC = 0.5; q = np.linspace(0.3, 1.0, 3000)
Ps = np.clip((q - PC) / (1 - PC), 0, None) ** 0.25
W = 0.012; g = np.exp(-0.5 * ((q[:, None] - q[None, :]) / W) ** 2); g /= g.sum(1, keepdims=True); Pc = g @ Ps
f = lambda x: float(np.interp(x, q, Pc))
bx.axvspan(0.3, PC, color="#f1f1f1", lw=0, zorder=0); bx.axvline(PC, c=INK2, lw=0.8, ls=(0, (3, 2)))
bx.text(PC - 0.008, 1.12, "threshold p$_c$", ha="right", va="top", fontsize=7, color=INK2)
bx.text(0.4, 0.42, "disconnected", rotation=90, ha="center", va="center", fontsize=7.5, color=INK2)
bx.plot(q, Pc, c=INK, lw=2.2, zorder=2)
TR = {"HS8": (BLUE, (0.485, 0.80, 0.62)), "HS4": (ORNG, (0.86, 0.95, 0.885))}
for hs, (col, (q0, q1, q2)) in TR.items():
    pts = [(x, f(x)) for x in (q0, q1, q2)]
    bx.add_patch(FancyArrowPatch(pts[0], pts[1], arrowstyle="-|>", mutation_scale=12, lw=1.6, color=col, connectionstyle="arc3,rad=-0.25", zorder=4, shrinkA=5, shrinkB=6))
    bx.add_patch(FancyArrowPatch(pts[1], pts[2], arrowstyle="-|>", mutation_scale=12, lw=1.6, ls=(0, (4, 2)), color=col, connectionstyle="arc3,rad=-0.45", zorder=4, shrinkA=6, shrinkB=5))
    for (x, y), mk, fc, s in zip(pts, ("o", "v", "o"), ("white", "white", col), (60, 70, 60)):
        bx.scatter(x, y, marker=mk, s=s, c=fc, edgecolor=col, lw=1.6, zorder=5)
bx.text(0.64, 0.42, "tight patch at a cluster margin:\ncrosses k$_c$, the network crosses p$_c$\n→ new connections persist (irreversible)",
        fontsize=7, color=BLUE, ha="left", va="top")
bx.text(0.905, 1.075, "open patch on the backbone:\nfar above p$_c$, small change", fontsize=7, color=ORNG, ha="center", va="bottom")
bx.set_xlim(0.3, 1.0); bx.set_ylim(-0.05, 1.25); bx.set_xticks([PC]); bx.set_xticklabels(["p$_c$"]); bx.set_yticks([])
bx.set_xlabel("fraction of fractures above the conductive threshold, p", fontsize=8)
bx.set_ylabel("network connectivity\n(spanning-cluster strength)", fontsize=8)
for sp in ("top", "right"): bx.spines[sp].set_visible(False)
bx.set_title("b.  Network: connectivity of the stimulated fault zones", loc="left", fontsize=8.5, fontweight="bold")
leg = [Line2D([], [], c=BLUE, lw=1.8), Line2D([], [], c=ORNG, lw=1.8),
       Line2D([], [], ls="", marker="o", ms=6, mfc="white", mec=INK, mew=1.3), Line2D([], [], ls="", marker="v", ms=6.5, mfc="white", mec=INK, mew=1.3),
       Line2D([], [], ls="", marker="o", ms=6, mfc=INK, mec=INK)]
fig.legend(leg, ["tight patch (HS8, S1.0)", "open patch (HS4, S3.1)", "natural state", "during stimulation", "after stimulation (residual)"],
           loc="lower center", ncol=5, fontsize=6.6, frameon=False, bbox_to_anchor=(0.53, -0.005), handlelength=1.5, columnspacing=1.1)
for e in ("png", "pdf"): fig.savefig(f"/home/claude/audited/figures_out/concept_local_global.{e}", dpi=300)
print({h: {k: round(v, 2) for k, v in p.items() if k.startswith("k")} for h, p in P.items()})
