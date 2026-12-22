"""v3 (22 Dec 2026): v2 with the legend moved below the panels (v2: legend overlapped the notes) and the header fixed.
v2 (22 Dec 2026): draws the fracture segments of each network overlaid (semi-transparent) instead of 0.5 m cells, so fractures stay
straight (v1 staircases came from the rasterising). Reads out/flow_channels_ens_v2.
Original v1 docstring:
Ensemble flow channels, FIGURE step (22 Dec 2026; DESCRIPTIVE, post hoc). Reads out/flow_channels_ens_v1/*.npz (flow_channels_ens_v1.py) for
the five best networks of the flow-path test (held-out whitened RMS <= 1.2: M-B 34, 36, 41; v15 35, 36).
Top row: share of networks in which a 0.5 m cell holds a segment carrying >= 1 % of the injected flow (main flow paths), per state.
Bottom row: change of that share, state minus before. Steady injection at one source, tunnel drained.
usage (from dfnhm/examples): python3 fig_flow_channels_ens_v1.py inj2p4|inj1p4|inj1p1 -> figures_out/paper/fig_flow_channels_ens_<src>_v1.png/.pdf"""
import os, sys, json, glob, numpy as np
SRC = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path[:0] = [HERE, os.path.join(HERE, "field_analysis")]
ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); STEM = os.path.join(ROOT, "figures_out", "paper", f"fig_flow_channels_ens_{SRC}_v3")
assert not os.path.exists(STEM + ".png")
BEST = ["mb_r34", "mb_r36", "mb_r41", "v15_r35", "v15_r36"]; EPS = 0.01
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize, TwoSlopeNorm, LinearSegmentedColormap
import isc_style as S
os.environ.setdefault("SITESEC", "sitesec_v15"); import importlib; Sm = importlib.import_module(os.environ["SITESEC"])
D = [np.load(os.path.join(HERE, "out", "flow_channels_ens_v2", f"{b}.npz")) for b in BEST]; M = [json.loads(str(d["_meta"])) for d in D]
STATES = ["PRE", "A", "B", "E1", "E2", "G", "GE"]
XY = [d[f"{SRC}|xy"] for d in D]; ON = {k: [d[f"{SRC}|{k}"] >= EPS for d in D] for k in STATES}; AL = 1.0 / len(D) + 0.06
st = {k: (np.median([m["stats"][f"{SRC}|{k}"]["Q_ratio"] for m in M]), np.median([m["stats"][f"{SRC}|{k}"]["J90"] for m in M])) for k in STATES}
g = M[0]["grid"]; xl, yl = tuple(g["xl"]), tuple(g["yl"])
IV = {k: np.mean([m["wells"][k] for m in M], 0) for k in M[0]["wells"]}; BH = np.asarray(M[0]["bh_segments"])
LBL = SRC.upper()[:4] + "-" + SRC[-1]
TIT = {"PRE": "Before", "A": "A: 1.5 m patch", "B": "B: seismic area", "E1": "E1: near events", "E2": "E2: along zone", "G": "G: gain-matched", "GE": "GE: matched + zone"}
S.apply(); W, H = 180, 110; fig = S.figure(W, H)
cmp = LinearSegmentedColormap.from_list("p", ["#c6dbef", "#6baed6", "#2171b5", "#08306b"]); npb = Normalize(0, 1)
cmd = LinearSegmentedColormap.from_list("d", [S.PRE, "#f2f2f2", S.POST]); nd = TwoSlopeNorm(vcenter=0, vmin=-1, vmax=1)
w, gap, x0 = 23.6, 1.35, 3.0; h = w * (yl[1] - yl[0]) / (xl[1] - xl[0]); ytop, ybot = 59.0, 17.5
def frame(ax):
    ax.set_xlim(xl); ax.set_ylim(yl); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(BH, colors="#555555", lw=0.6, zorder=4))
    for t in Sm.TUN: t = np.asarray(t) + Sm.SHIFT; ax.plot(t[:, 0], t[:, 1], color="#9a9a9a", lw=1.8, solid_capstyle="round", zorder=2)
    for k, p in IV.items(): ax.plot(*p, "o", ms=1.2, mfc="white", mec="#222222", mew=0.35, zorder=5)
    ax.plot(*IV[SRC], "*", ms=4.5, mfc="#ffd21a", mec="#222222", mew=0.35, zorder=6)
for i, k in enumerate(STATES):
    ax = S.axes(fig, x0 + i * (w + gap), ytop, w, h); frame(ax)
    for xy, on in zip(XY, ON[k]): ax.add_collection(LineCollection(xy[on], colors="#08306b", alpha=AL, lw=0.7, capstyle="round", zorder=3))
    ax.set_title(TIT[k], fontsize=6, color=S.INK, pad=2)
    if k != "PRE":
        ax.text(0.03, 0.02, f"Q ×{st[k][0]:.2f}\nJ90 {st[k][1]:.2f}", transform=ax.transAxes, va="bottom", fontsize=5.2, color=S.INK2,
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.5), zorder=7)
    S.letter(ax, "abcdefg"[i], dx_mm=-0.5, dy_mm=4.2)
    if i:
        axd = S.axes(fig, x0 + i * (w + gap), ybot, w, h); frame(axd)
        for xy, a, b0 in zip(XY, ON[k], ON["PRE"]):
            axd.add_collection(LineCollection(xy[a & ~b0], colors=S.POST, alpha=AL, lw=0.8, capstyle="round", zorder=3))
            axd.add_collection(LineCollection(xy[b0 & ~a], colors=S.PRE, alpha=AL, lw=0.8, capstyle="round", zorder=3))
        S.letter(axd, "hijklm"[i - 1], dx_mm=-0.5, dy_mm=1.0)
axl = S.axes(fig, x0, ybot, w, h); axl.axis("off"); axl.set_xticks([]); axl.set_yticks([])
axl.text(0, 1, f"Each network drawn\nsemi-transparent: the\ndarker, the more of the\n5 networks.\nh–m: red = becomes a\nmain path, blue = stops\nbeing one.\n\nStar: source {LBL}.\nCircles: intervals.\nGrey lines: boreholes.\nThick grey: tunnel.\n"
         "Q: injected flow,\nafter/before.\nJ90: overlap of the\nsegments carrying\n90 % of the flow.\n(medians, 5 networks)", va="top", fontsize=5.2, color=S.INK2, transform=axl.transAxes)
from matplotlib.lines import Line2D
lg = fig.add_axes([0, 0, 1, 1], facecolor="none"); lg.axis("off"); lg.set_xticks([]); lg.set_yticks([])
lg.legend([Line2D([], [], color="#08306b", lw=1.2), Line2D([], [], color=S.POST, lw=1.2), Line2D([], [], color=S.PRE, lw=1.2)],
          ["main flow path (≥ 1 % of injected flow), a–g", "becomes a main path, h–m", "stops being a main path, h–m"],
          loc="lower center", bbox_to_anchor=(0.5, 0.01), ncol=3, frameon=False, fontsize=6, handlelength=2.0)
fig.text(x0 / W, 106.0 / H, f"Five best networks (M-B 34, 36, 41; v15 35, 36), steady injection at {LBL}, tunnel drained. "
         "Descriptive (post hoc); geometry fixed, openings prescribed.", fontsize=6, color=S.INK2, va="bottom")
S.save(fig, STEM)
print(SRC, {k: (round(v[0], 2), round(v[1], 2)) for k, v in st.items()})
