"""Concept figure (6 Dec 2026), whole-system version: the network moves gradually along the percolation curve through the six stimulations
(step sizes from the v9 median Δlog D path, as panel c of campaign_path_v9_backflow); one inset (HS8 interval history). Derived from concept_local_global_inset.py.
Single-panel concept figure (5 Dec 2026): network connectivity vs fraction of conductive fractures (percolation sketch), with two
insets showing the permeability history of each stimulated patch (HS8 tight S1.0, HS4 open S3.1; measured pre/post pulse tests,
transient level from the Sneddon opening as in concept_transient_k.py). Same colours and state markers in the main plot and insets.
Run from isc_in/src."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, ConnectionPatch
from matplotlib.lines import Line2D
INK, INK2 = "#222222", "#6b6b6b"; BLUE, ORNG, PURP = "#1f5fc9", "#d98c1f", "#7b5ea7"
plt.rcParams.update({"font.size": 5.7, "font.family": "DejaVu Sans", "axes.linewidth": 1.0, "axes.edgecolor": INK2,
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
    a.axhline(KC, c=INK, lw=0.7, ls=(0, (3, 2)), zorder=1)
    a.text(4.55, KC - 0.15, "k$_c$", ha="right", va="top", fontsize=5.06, color=INK)
    xs, ys = history(hs); a.plot(xs, ys, c=c, lw=1.4, zorder=3)
    a.scatter([X_NAT], [p["k0"]], s=17, marker="o", c="white", edgecolor=c, lw=1.6, zorder=5)
    a.scatter([X_INJ], [p["kinj"]], s=21, marker="v", c="white", edgecolor=c, lw=1.6, zorder=5)
    a.scatter([X_RES], [p["k1"]], s=17, marker="o", c=c, edgecolor="white", lw=0.6, zorder=5)
    rng = np.random.default_rng(3 if hs == "HS8" else 5)   # seismicity during injection, schematic, along the inset floor
    xe = np.concatenate([rng.uniform(1.15, 2.3, 200), 2.3 + rng.exponential(0.07, 30)])
    h, e = np.histogram(xe, bins=np.linspace(0, 4.6, 70)); top = -18.6 + 0.9 * h / h.max()
    a.bar(e[:-1], top + 18.6, width=np.diff(e), bottom=-18.6, align="edge", color=PURP, alpha=0.55, lw=0, zorder=1)
    a.set_xlim(0, 4.6); a.set_ylim(-18.6, -9.8); a.set_xticks([]); a.set_yticks([])
    a.set_ylabel("log k", fontsize=5.06, labelpad=1); a.set_xlabel("time →", fontsize=5.00, labelpad=1, loc="right")
    for sp in a.spines.values(): sp.set_visible(True); sp.set_linewidth(0.8); sp.set_color("#4a4a4a")
    a.patch.set_facecolor("white"); a.patch.set_alpha(1.0)


HSC = {"HS2": "tab:blue", "HS4": "tab:orange", "HS5": "tab:green", "HS3": "tab:purple", "HS8": "tab:red", "HS1": "tab:brown"}   # matplotlib tab10 (6 Dec, Bernard)
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
PATHD = np.array([0, 0.0, 0.116, 0.308, 0.377, 0.714, 0.714])     # v9 median pair bottleneck Δlog T* after each stimulation (rev 292; tested vs pair D, rev 294)
P["HS8"]["col"] = HSC["HS8"]
fig, bx = plt.subplots(figsize=(3.16, 3.85))
fig.subplots_adjust(left=0.07, right=0.985, top=0.798, bottom=0.156)
PC = 0.5; q = np.linspace(0.3, 1.0, 3000)
Ps = np.clip((q - PC) / (1 - PC), 0, None) ** 0.25
W = 0.0015; g = np.exp(-0.5 * ((q[:, None] - q[None, :]) / W) ** 2); g /= g.sum(1, keepdims=True); Pc = g @ Ps
f = lambda x: float(np.interp(x, q, Pc))
bx.axvspan(0.3, PC, color="#f1f1f1", lw=0, zorder=0)
bx.axvline(PC, ymin=0.0, ymax=1.0, c=INK2, lw=0.8, zorder=1)
bx.text(PC - 0.006, 0.13, "threshold T$^*_c$", ha="right", va="bottom", fontsize=6.00, color=INK2)
bx.text(0.31, 0.02, "disconnected", ha="left", va="bottom", fontsize=6.00, color=INK2)
bx.plot(q, Pc, c=INK, lw=1.6, zorder=2)
P0, SC = 0.53, 0.42                                   # schematic: natural state just above p_c; p shift proportional to the model Δlog D
xp = P0 + SC * np.maximum(PATHD, 0)
pts = [(x, f(x)) for x in xp]
bx.scatter(*pts[0], marker="o", s=29, c="white", edgecolor=INK, lw=1.6, zorder=6)
bx.text(pts[0][0] + 0.014, pts[0][1] - 0.04, "natural\n(Jan 2017)", fontsize=5.37, color=INK, ha="left", va="top")
LBL = {"HS2": (-0.07, 0.05), "HS4": (-0.045, 0.06), "HS5": (-0.03, 0.095), "HS3": (0.035, -0.075), "HS8": (-0.04, 0.085), "HS1": (0.11, -0.09)}
for k, hs in enumerate(ORDER):
    c = HSC[hs]; a, b = pts[k], pts[k + 1]
    xd = max(a[0], b[0]) + 0.03 + 0.05 * max(PATHD[k + 1] - PATHD[k], 0) / 0.34   # transient excursion during injection
    d = (xd, f(xd))
    bx.add_patch(FancyArrowPatch(a, d, arrowstyle="-|>", mutation_scale=6.5, lw=1.0, color=c, alpha=0.8, connectionstyle="arc3,rad=-0.35", zorder=3, shrinkA=4, shrinkB=4))
    bx.add_patch(FancyArrowPatch(d, b, arrowstyle="-|>", mutation_scale=6.5, lw=1.0, ls=(0, (3, 1.5)), color=c, alpha=0.8, connectionstyle="arc3,rad=-0.35", zorder=3, shrinkA=4, shrinkB=4))
    bx.scatter(*d, marker="v", s=12, c="white", edgecolor=c, lw=1.2, zorder=5)
    bx.scatter(*b, marker="o", s=20, c=c, edgecolor="white", lw=0.7, zorder=6)
    dx, dy = LBL[hs]
    bx.annotate({"HS2": "HS2 (no step)", "HS1": "HS1 (no step)\n= post"}.get(hs, hs), b, xytext=(b[0] + dx, b[1] + dy), fontsize=5.06, color=c, fontweight="bold", ha="center", va="center",
                arrowprops=dict(arrowstyle="-", color=c, lw=0.6, shrinkA=1, shrinkB=4), zorder=7)
bx.text(0.31, 1.27, "residual shifts\naccumulate; steps:\nv9 median pair\nbottleneck (\u0394log T*);\naxis schematic", fontsize=5.06, color=INK2, ha="left", va="top")
bx.set_xlim(0.3, 1.0); bx.set_ylim(-0.05, 1.3); bx.set_xticks([PC]); bx.set_xticklabels(["T$^*_c$"], fontsize=6.32); bx.set_yticks([])
bx.set_xlabel("bottleneck (critical-path) transmissivity, log T*", fontsize=6.63)
bx.set_ylabel("network connectivity", fontsize=6.63)
for sp in bx.spines.values(): sp.set_visible(True); sp.set_linewidth(0.8); sp.set_color("#4a4a4a")
ib = bx.inset_axes([0.745, 0.08, 0.22, 0.28]); draw_inset(ib, "HS8")
bx.text(0.705, 0.22, "HS8\ninterval\n(S1.0)", transform=bx.transAxes, ha="right", va="center", fontsize=5.56, color=HSC["HS8"], fontweight="bold")
for xyA, xyB, rad in (((0.0, 1.0), pts[4], -0.2), ((1.0, 1.0), pts[5], -0.35)):   # inset pre/post markers -> HS8 start/end on the curve
    con = ConnectionPatch(xyA=xyA, coordsA=ib.transAxes, xyB=xyB, coordsB=bx.transData, color="k", lw=0.6, zorder=1,
                          connectionstyle=f"arc3,rad={rad}", shrinkA=4, shrinkB=4)
    fig.add_artist(con)

# top panel: injection pressure and seismicity of the six stimulations, each on its own clock, cuts (//) between tests; spans p_c to the right edge
import glob, matplotlib.transforms as mtr
from matplotlib.patches import Rectangle
SRC = "/tmp/hs_x"; GAP = 0.07; OFF, WIN, INJ, xt, breaks, x0 = {}, {}, {}, [], [], 0.0
for hs in ORDER:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0], usecols=["time_datenum", "Injection_Pressure_MPa"])
    INJ[hs] = (d.time_datenum.values[::20], d.Injection_Pressure_MPa.values[::20]); WIN[hs] = (d.time_datenum.values[0], d.time_datenum.values[-1])
    a_, b_ = WIN[hs]; OFF[hs] = x0 - a_; xt.append(x0 + (b_ - a_) / 2); x0 += (b_ - a_) + GAP; breaks.append(x0 - GAP / 2)
breaks = breaks[:-1]; XMAX = x0 - GAP
cat = pd.read_csv("data/seismic_catalogue_viewer.csv", parse_dates=["time_utc"]).dropna(subset=["MA"])
ts = cat.time_utc; cat["dn"] = ts.map(pd.Timestamp.toordinal).values + 366 + (ts.dt.hour.values * 3600 + ts.dt.minute.values * 60 + ts.dt.second.values) / 86400.0
bp = bx.get_position(); xpc = bp.x0 + bp.width * (PC - 0.3) / 0.7
tx = fig.add_axes([xpc, 0.825, bp.x1 - xpc, 0.135]); sx = tx.twinx()
for hs in ORDER:
    t, p = INJ[hs]; tx.plot(t + OFF[hs], p, c=HSC[hs], lw=0.7, zorder=3)
    g = cat[cat.hs == hs]; a_, b_ = WIN[hs]; e = np.linspace(a_, b_, max(4, int((b_ - a_) / (XMAX / 160))))
    h, _ = np.histogram(g.dn, bins=e); sx.bar(e[:-1] + OFF[hs], h, width=np.diff(e), align="edge", color=PURP, alpha=0.55, lw=0, zorder=1)
    tx.text(OFF[hs] + (a_ + b_) / 2, 1.04, hs, transform=mtr.blended_transform_factory(tx.transData, tx.transAxes), ha="center", va="bottom", fontsize=5.0, color=HSC[hs], fontweight="bold")
tx.set_zorder(sx.get_zorder() + 1); tx.patch.set_visible(False)
tx.set_xlim(-0.01, XMAX + 0.01); tx.set_xticks([]); tx.set_ylim(0, 15); tx.set_yticks([0, 10]); tx.set_ylabel("p (MPa)", fontsize=5.0, labelpad=1)
sx.set_yscale("log"); sx.set_ylim(0.8, None); sx.set_yticks([]); sx.minorticks_off()
for a in (tx, sx):
    a.tick_params(labelsize=5.0, length=2, pad=1)
    for k_, sp in a.spines.items(): sp.set_visible(k_ in ("left", "bottom")); sp.set_linewidth(0.8); sp.set_color("#4a4a4a")
tr = mtr.blended_transform_factory(tx.transData, tx.transAxes)
for xb in breaks:
    w = GAP * 0.45
    tx.add_patch(Rectangle((xb - w / 2, -0.06), w, 0.12, transform=tr, fc="white", ec="none", clip_on=False, zorder=10))
    for dx_ in (-w / 2, w / 2): tx.plot([xb + dx_ - 0.012, xb + dx_ + 0.012], [-0.09, 0.09], transform=tr, c="#4a4a4a", lw=0.7, clip_on=False, zorder=11)
leg = [Line2D([], [], ls="", marker="o", ms=4.8, mfc="white", mec=INK, mew=1.3), Line2D([], [], ls="", marker="v", ms=5.2, mfc="white", mec=INK, mew=1.3),
       Line2D([], [], ls="", marker="o", ms=4.8, mfc=INK, mec=INK), Line2D([], [], c=INK, lw=0.8, ls=(0, (3, 2)))]
fig.legend(leg, ["natural state", "during stimulation", "after stimulation (residual)", "conductive threshold k$_c$"],
           loc="lower center", ncol=2, fontsize=5.00, frameon=False, bbox_to_anchor=(0.52, -0.005), handlelength=1.2, columnspacing=0.9, handletextpad=0.4, markerscale=0.7)
tx.legend([Rectangle((0, 0), 1, 1, fc=PURP, alpha=0.55, lw=0)], ["seismicity\n(event count)"], loc="center right", bbox_to_anchor=(-0.17, 0.5), fontsize=5.0, frameon=False, handlelength=1.2, handleheight=0.9, handletextpad=0.4)
for e in ("png", "pdf"): fig.savefig(f"/home/claude/audited/figures_out/concept_system_path.{e}", dpi=300)
