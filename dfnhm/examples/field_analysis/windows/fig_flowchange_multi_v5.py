"""v5 (29 Dec 2026): v4 on out/flowchange_multi_v5 (post-audit states scen_gk9_v28, pre' vs GK9o2m, gated steady solver); same layout.
Figure (25 Dec 2026, descriptive; Bernard 14:12): flow-path changes of the cross-hole tests pooled over the 9 field-like networks
(out/flowchange_multi_v5; definitions in the running log before computing). (a-c) 0.5 m grid of the 53 m view: pooled route-weighted mean change
per cell over all networks, (a) simulated onset dlog D_app, (b) simulated Theis dlog D, (c) field onset dlog D_app on each network's routes;
opacity = number of networks with a tested route in the cell (1-9); fault traces (identical in all networks) and test intervals; black dots =
cells with a bridge in at least one network (size = number of networks). (d) route-weighted mean per zone: median over the 9 networks (bar),
range (whisker) and each network (dots).
v2: y range of d extended so the legend clears the S1 whisker (v1: overlapped); same data.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_flowchange_multi_v5.py -> figures_out/paper/fig_flowchange_multi_v5.png/.pdf"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_flowchange_multi_v5"); assert not os.path.exists(STEM + ".png")
D = os.path.join(EX, "out", "flowchange_multi_v5"); SUM = json.load(open(os.path.join(D, "summary.json"))); SEEDS = SUM["seeds"]; KEYS = ("sim_on", "sim_D", "field_on")
C0 = np.array([82.0, 92.5]); HALF = 26.5; DX = 0.5; NG = int(round(2 * HALF / DX))
NUM = {k: np.zeros((NG, NG)) for k in KEYS}; DEN = {k: np.zeros((NG, NG)) for k in KEYS}; NN = {k: np.zeros((NG, NG), int) for k in KEYS}; BR = np.zeros((NG, NG), int)
for sd in SEEDS:
    g = np.load(os.path.join(D, f"g{sd}.npz"))
    for k in KEYS: NUM[k] += g[f"num_{k}"]; DEN[k] += g[f"den_{k}"]; NN[k] += (g[f"den_{k}"] > 0)
    BR += (g["bridge"] > 0)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, 27); fw = M.fw; net = fw.m.net; Zm = fw.Z; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); bh = np.asarray(fw.S["bh"], bool)
fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; isf = np.asarray(net.fr.is_fault, bool)[fid]; FN = list(Zm.FNAMES); zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone])
SEG = np.stack([X[si], X[sj]], 1)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import isc_style as ST
CZ = dict(S1="#e66101", S3="#2e8b3a"); ext = (C0[0] - HALF, C0[0] + HALF, C0[1] - HALF, C0[1] + HALF)
ST.apply(); W, H = 180, 152; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; yA = 86.0
PAN = [("sim_on", "simulated: onset Δlog D$_{app}$", TwoSlopeNorm(0, -0.6, 0.6)), ("sim_D", "simulated: Theis Δlog D", TwoSlopeNorm(0, -1.0, 1.0)), ("field_on", "field: onset Δlog D$_{app}$ on the model routes", TwoSlopeNorm(0, -0.6, 0.6))]
cm = plt.cm.RdBu_r
for j, (k, ttl, nrm) in enumerate(PAN):
    ax = ST.axes(fig, x0s[j], yA, s, s); ax.set_xlim(ext[:2]); ax.set_ylim(ext[2:]); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    mean = np.where(DEN[k] > 0, NUM[k] / np.where(DEN[k] > 0, DEN[k], 1), np.nan); rgba = cm(nrm(np.nan_to_num(mean))); rgba[..., 3] = np.where(DEN[k] > 0, 0.35 + 0.65 * NN[k] / len(SEEDS), 0)
    ax.imshow(rgba, origin="lower", extent=ext, interpolation="nearest", zorder=1)
    for z in ("S1", "S3"): ax.add_collection(LineCollection(SEG[(zs == z) & isf & ~bh], colors=CZ[z], lw=0.45, alpha=0.7, zorder=0.5))
    yy, xx = np.where(BR > 0); ax.scatter(ext[0] + (xx + 0.5) * DX, ext[2] + (yy + 0.5) * DX, s=0.6 + 0.9 * BR[yy, xx], c="#111111", lw=0, zorder=3)
    for w_ in net.wells: ax.plot(*X[net.wells[w_]][:2], "o", ms=2.6, mfc="white", mec="#222222", mew=0.5, zorder=4)
    npairs = int(np.median([r["pairs"][k] for r in SUM["networks"]])); ax.set_title(f"{ttl}\n(9 networks; median {npairs} pairs per network)", fontsize=5.9, pad=3); ST.letter(ax, "abc"[j], dx_mm=-1.0, dy_mm=6.0)
    sm = plt.cm.ScalarMappable(nrm, cm); cb = fig.colorbar(sm, cax=ST.axes(fig, x0s[j] + 6, yA - 6.0, s - 12, 1.8), orientation="horizontal", extend="both"); cb.ax.tick_params(labelsize=5.0); cb.outline.set_edgecolor(ST.SPC)
dax = ST.axes(fig, 16, 22, 160, 40); labs = ["S1", "S3", "background", "bridges"]; xx = np.arange(4); wd = 0.26; cols = ["#b2182b", "#ef8a62", "#222222"]
names = ["simulated onset Δlog D$_{app}$", "simulated Theis Δlog D", "field onset Δlog D$_{app}$"]; rng = np.random.default_rng(1)
for i, k in enumerate(KEYS):
    md = [SUM["zones"][l][k]["median"] if SUM["zones"][l][k] else np.nan for l in labs]; lo = [SUM["zones"][l][k]["min"] for l in labs]; hi = [SUM["zones"][l][k]["max"] for l in labs]
    x_ = xx + (i - 1) * wd; dax.bar(x_, md, wd, color=cols[i], alpha=0.8, label=names[i]); dax.errorbar(x_, md, yerr=[np.array(md) - lo, np.array(hi) - md], fmt="none", ecolor="#555555", elinewidth=0.6, capsize=1.2)
    for jj, l in enumerate(labs):
        v = [r["zones"][l][k] for r in SUM["networks"] if r["zones"][l][k] is not None]; dax.scatter(x_[jj] + rng.uniform(-0.07, 0.07, len(v)), v, s=4, c="white", edgecolors="#333333", linewidths=0.4, zorder=4)
dax.axhline(0, c=ST.SPC, lw=0.6); dax.set_ylim(0, 1.18); dax.set_xticks(xx); dax.set_xticklabels(["S1 fault zones", "S3 fault zones", "background fractures", "bridges (reactivated)"], fontsize=5.8)
dax.set_ylabel("route-weighted mean change"); dax.legend(fontsize=5.2, frameon=False, ncol=3, loc="upper left"); dax.set_title("by structure: median over the 9 networks, range and each network", fontsize=6.2, pad=3); ST.letter(dax, "d", dx_mm=-12, dy_mm=1.5)
fig.legend(handles=[Line2D([], [], c=CZ["S1"], lw=1, label="S1 fault trace"), Line2D([], [], c=CZ["S3"], lw=1, label="S3 fault trace"), Line2D([], [], ls="", marker="o", ms=2.5, mfc="#111111", mec="none", label="bridge cell (size = networks)"),
                    Line2D([], [], ls="", marker="o", ms=3, mfc="white", mec="#222222", label="test interval")], loc="lower left", bbox_to_anchor=(4 / W, 6.0 / H), ncol=4, fontsize=5.4, frameon=False, handlelength=1.6)
fig.text(4 / W, 0.8 / H, "Per-pair changes of the simulated (local gain-matched opening + bridges vs before) and field repeat cross-hole tests, placed on each network's model routes (dipole flow\n"
         "source → observer, segments carrying ≥ 1 % of the pair flow, weighted by that share) and pooled on a 0.5 m grid; opacity = networks with a tested route in the cell. View 53 m × 53 m.", fontsize=5.0, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
