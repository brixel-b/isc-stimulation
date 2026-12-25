"""Figure (25 Dec 2026, descriptive; Bernard 05:16 'Ok', dissection item 3): the K9o bridges of G1 network 27 and the flow they redirect.
Apertures from out/scen_k9abl_v20 (pre' = sealed fractures closed; bridges: HS4 -> PRP1-3, HS3 -> PRP1-2, HS1 -> INJ1-2, 4.0-4.5 m each).
(a) network: fault-core traces and damage-zone fractures coloured by zone (S1 orange, S3 green), bridges as thick black-edged segments,
stimulated intervals (stars) and bridge targets (circles). (b, c) change of steady flow share log10(|q|/Q K9o / |q|/Q pre') from INJ1-1 and
from PRP1-2 (steady flow to the 160 m edge, diagnostic boundary), segments carrying >= 1e-3 of the flow in either state.
v4: HS3 and HS1 labels moved off the bridge target and the bridge (v3: overlapping).
v3: legend moved below panel a, bridge labels offset clear of the lines, stars above bridges (v2: legend over HS1 bridge and star).
v2: zone index mapped to S1/S3 through the site fault names; header shortened (v1 failed the layout check).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_bridges27_v4.py -> figures_out/paper/fig_bridges27_v4.png/.pdf"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_bridges27_v4"); assert not os.path.exists(STEM + ".png")
SEED = 27; os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json")))
I = C.setup_env("v16u8", CAL, 160); M = C.Model(I, SEED); fw = M.fw; net = fw.m.net; Zm = fw.Z
from dfnhm.backbone import analyse
X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", f"seg_{SEED}.npz"))
si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); bh = np.asarray(fw.S["bh"], bool); SEG = np.stack([X[si], X[sj]], 1)
fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; isf = np.asarray(net.fr.is_fault, bool)[fid]; print("zones", sorted(set(map(str, np.unique(zone)))))
FN = list(Zm.FNAMES); zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone]); print("faults", FN)
BR = {h: (np.log10(Z[f"b_K9o:{h}"]) - np.log10(Z["b_pre"])) > 0.3 for h in ("HS4", "HS3", "HS1")}; TGT = dict(HS4="prp1p3", HS3="prp1p2", HS1="inj1p2")
for h, m in BR.items(): print(h, "bridge segments", int(m.sum()), "length %.1f" % np.asarray(net.seg_len)[m].sum())
Q = {}
for src in ("inj1p1", "prp1p2"):
    for k in ("pre", "K9o"):
        A = analyse(fw.m, Z[f"b_{k}"], mode="radial", well=src); q = np.abs(A["field"]["q"]) / abs(A["Q"]); q[~A["field"]["live"]] = 0; Q[(src, k)] = q
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D
import isc_style as ST
CZ = dict(S1="#e66101", S3="#2e8b3a"); c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5)
cmD = LinearSegmentedColormap.from_list("d", ["#b2182b", "#f4a582", "#e0e0e0", "#92c5de", "#2166ac"]); nD = TwoSlopeNorm(0, -1.5, 1.5)
ST.apply(); W, H = 180, 84; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; y0 = 20.0
def base(ax, light=False):
    ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(SEG[~bh], colors="#ececec", lw=0.25, zorder=1)); ax.add_collection(LineCollection(SEG[bh], colors="#555555", lw=0.5, zorder=2))
a = ST.axes(fig, x0s[0], y0, s, s); base(a)
for z in ("S1", "S3"):
    dz = (zs == z) & ~isf & ~bh; tr = (zs == z) & isf & ~bh
    a.add_collection(LineCollection(SEG[dz], colors=CZ[z], lw=0.35, alpha=0.45, zorder=2)); a.add_collection(LineCollection(SEG[tr], colors=CZ[z], lw=1.3, zorder=3))
for h, m in BR.items():
    a.add_collection(LineCollection(SEG[m], colors="#111111", lw=3.0, zorder=4, capstyle="round")); a.add_collection(LineCollection(SEG[m], colors="#ffd92f", lw=1.6, zorder=5, capstyle="round"))
    mid = SEG[m].reshape(-1, 2).mean(0); dx, dy, ha = dict(HS4=(1.8, 1.6, "left"), HS3=(-5.0, 0.0, "right"), HS1=(3.5, -4.5, "left"))[h]; a.text(mid[0] + dx, mid[1] + dy, h, fontsize=6.0, fontweight="bold", ha=ha, zorder=9, bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.8))
for h in ("HS4", "HS3", "HS1"):
    a.plot(*Zm.XY[Zm.INJ[h]], "*", ms=6.5, mfc="#e6550d", mec="#222222", mew=0.4, zorder=8); a.plot(*X[net.wells[TGT[h]]], "o", ms=4.0, mfc="white", mec="#222222", mew=0.7, zorder=6)
a.set_title("Bridges (yellow) and fault zones\nG1 network 27", fontsize=6.4, pad=3); ST.letter(a, "a", dx_mm=-1.0, dy_mm=1.5)
a.legend(handles=[Line2D([], [], c=CZ["S1"], lw=1.3, label="S1 trace / damage zone"), Line2D([], [], c=CZ["S3"], lw=1.3, label="S3 trace / damage zone"),
                  Line2D([], [], ls="", marker="*", ms=6, mfc="#e6550d", mec="#222222", label="stimulated interval"), Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec="#222222", label="bridge target")],
         loc="upper left", bbox_to_anchor=(0.0, -0.03), ncol=2, fontsize=5.2, frameon=False, handlelength=1.4, columnspacing=0.8, borderpad=0.0)
for j, (src, lab) in enumerate((("inj1p1", "INJ1-1 (field +0.38, model +0.62)"), ("prp1p2", "PRP1-2 (field +0.18, model \u22120.24)"))):
    ax = ST.axes(fig, x0s[j + 1], y0, s, s); base(ax); qa, qb = Q[(src, "pre")], Q[(src, "K9o")]; m = (np.maximum(qa, qb) >= 1e-3) & ~bh
    d = np.log10(np.clip(qb[m], 1e-6, None) / np.clip(qa[m], 1e-6, None)); o = np.argsort(np.abs(d))
    ax.add_collection(LineCollection(SEG[m][o], colors=cmD(nD(np.clip(d[o], -1.5, 1.5))), lw=0.9, zorder=3))
    for h, mm in BR.items(): ax.add_collection(LineCollection(SEG[mm], colors="#111111", lw=1.8, zorder=4))
    ax.plot(*X[net.wells[src]], "*", ms=6.5, mfc="#e6550d", mec="#222222", mew=0.4, zorder=6)
    ax.set_title(f"flow change from {lab.split(' ')[0]}\nonset change {lab.split('(')[1][:-1]}", fontsize=6.4, pad=3); ST.letter(ax, "bc"[j], dx_mm=-1.0, dy_mm=1.5)
cb = ST.axes(fig, x0s[1] + 12, 10.0, 2 * s + gx - 24, 2.0); bar = fig.colorbar(plt.cm.ScalarMappable(nD, cmD), cax=cb, orientation="horizontal", extend="both"); bar.ax.tick_params(labelsize=5.6); bar.outline.set_edgecolor(ST.SPC)
fig.text((x0s[1] + s + gx / 2) / W, 2.5 / H, "log$_{10}$ flow share after / before (b, c); black: bridges", fontsize=5.8, ha="center", va="bottom")
fig.text(x0s[0] / W, (H - 2.0) / H, "K9o (best-placed 5 m per stimulation, upper bound): only HS4, HS3, HS1 had an eligible bridge. Steady flow to the 160 m edge (diagnostic).",
         fontsize=5.8, color=ST.INK2, va="top")
ST.save(fig, STEM)
