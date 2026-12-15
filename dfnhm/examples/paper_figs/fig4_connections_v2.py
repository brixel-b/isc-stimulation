"""Paper Fig. 4 (draft v2, 15 Dec 2026; v2: 4 mm gap between panels (scale 2.69 mm per m, 0.96 x Fig. 2b), fault labels de-overlapped): network scale, FIELD DATA. Source-receiver couplings from the repeat cross-hole tests
(FLD3 classification, 204 pairs = 12 sources tested in both campaigns x 17 receivers; class_3) drawn in the borehole-plane section,
with the located events within +-3 m of the section (site_geom.json, Villiger et al. catalogue) coloured by stimulation.
a: couplings present before stimulation (both 57 + lost 2). b: couplings gained (19) and lost (2).
Window and scale as Fig. 2b (x -17.05..14.45, y -25..6.5 m in the plane frame; 2.81 mm per m)."""
import os, sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
H = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(H, "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
plt.rcParams.update({"font.size": 7, "axes.edgecolor": "#8a8a8a", "axes.linewidth": 0.7, "axes.titleweight": "bold", "axes.titlesize": 7.5, "axes.titlelocation": "left"})
G = json.load(open(os.path.join(EX, "..", "field", "site_geom.json"))); IV = {k: np.array(v) for k, v in G["intervals"].items()}
F = pd.read_csv(os.path.join(EX, "out", "fld3", "pairs.csv"))
XL, YL = (-17.05, 14.45), (-25.0, 6.5); S_MM = 0.96*min(0.315*180/20.0, 0.63*120/26.9)
STIM = {"HS1": "inj2p1", "HS2": "inj1p1", "HS3": "inj1p2", "HS4": "inj1p4", "HS5": "inj1p3", "HS8": "inj1p5"}
FZ = {"HS1": "S1.3", "HS2": "S1.2", "HS3": "S1.1", "HS4": "S3.1", "HS5": "S3.2", "HS8": "S1.0"}
EC = {"HS8": "#fdb863", "HS3": "#e66101", "HS2": "#b35806", "HS1": "#7f3b08", "HS4": "#2e8b3a", "HS5": "#1b5e20"}   # S1 stimulations oranges, S3 greens
CB, CG, CL = "#2a6fdb", "#d7301f", "#555555"
W_, H_ = S_MM*(XL[1] - XL[0]), S_MM*(YL[1] - YL[0])
fig = plt.figure(figsize=(180/25.4, (H_ + 34)/25.4)); FH = H_ + 34
axs = [fig.add_axes([(90 - 2 - W_)/180, 24/FH, W_/180, H_/FH]), fig.add_axes([(90 + 2)/180, 24/FH, W_/180, H_/FH])]
def base(ax, title):
    for z, f in G["faults"].items():
        ss = np.linspace(f["smin"], f["smax"], 200); p = np.array(f["c"]) + ss[:, None]*np.array(f["t"])
        ax.plot(p[:, 0], p[:, 1], c="#9a9a9a", lw=0.7, ls="--", zorder=1)
        k = (p[:, 0] > XL[0] + 1) & (p[:, 0] < XL[1] - 1) & (p[:, 1] > YL[0] + 1) & (p[:, 1] < YL[1] - 1)
        if k.any(): q = p[k][int((0.12 if z.startswith('S3') else 0.85)*k.sum())]; ax.text(q[0], q[1] + 0.5, z, fontsize=5.5, color="#777777")
    for hs, ev in G["events"].items():
        e = np.array(ev); ax.scatter(e[:, 0], e[:, 1], s=1.2, c=EC[hs], alpha=0.55, lw=0, zorder=2)
    for k, p in IV.items():
        ax.plot(*p, "o", ms=3, mfc="white", mec="#333333", mew=0.7, zorder=6)
    for hs, k in STIM.items():
        p = IV[k]; ax.plot(*p, "o", ms=8, mfc="none", mec=EC[hs], mew=1.2, zorder=7); ax.text(p[0] + 0.9, p[1] + 0.6, hs, fontsize=6, color=EC[hs], fontweight="bold", zorder=8)
    ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title)
    ax.plot([XL[1] - 6.5, XL[1] - 1.5], [YL[0] + 1.2]*2, c="k", lw=1); ax.text(XL[1] - 4, YL[0] + 1.6, "5 m", ha="center", fontsize=6)
seg = lambda D: [np.vstack([IV[a], IV[b]]) for a, b in zip(D.source, D.obs) if a in IV and b in IV]
pre = F[F.class_3.isin(["both", "lost"])]; gai = F[F.class_3 == "gained"]; los = F[F.class_3 == "lost"]
base(axs[0], f"a. Couplings before stimulation ({len(pre)})")
axs[0].add_collection(LineCollection(seg(pre), colors=CB, lw=0.7, alpha=0.6, zorder=3))
base(axs[1], f"b. Couplings gained ({len(gai)}) and lost ({len(los)}) after stimulation")
axs[1].add_collection(LineCollection(seg(F[F.class_3 == "both"]), colors="#c9c9c9", lw=0.5, zorder=3))
axs[1].add_collection(LineCollection(seg(gai), colors=CG, lw=1.3, alpha=0.85, zorder=4))
axs[1].add_collection(LineCollection(seg(los), colors=CL, lw=1.1, ls=(0, (3, 2)), zorder=4))
n_ev = {hs: len(v) for hs, v in G["events"].items()}
h1 = [Line2D([], [], c=CB, lw=1, label="coupled before (a)"), Line2D([], [], c="#c9c9c9", lw=1, label="coupled in both campaigns (b)"),
      Line2D([], [], c=CG, lw=1.4, label="gained"), Line2D([], [], c=CL, lw=1.1, ls=(0, (3, 2)), label="lost"),
      Line2D([], [], ls="", marker="o", ms=3, mfc="white", mec="#333333", label="test interval"), Line2D([], [], c="#9a9a9a", lw=0.8, ls="--", label="fault-zone trace")]
h2 = [Line2D([], [], ls="", marker="o", ms=4, mfc=EC[hs], mec="none", label=f"{hs} ({FZ[hs]}, {STIM[hs][:-2].upper()}-{STIM[hs][-1]}): {n_ev[hs]}") for hs in ["HS4", "HS5", "HS8", "HS3", "HS2", "HS1"]]
fig.legend(handles=h1, loc="lower left", ncol=3, fontsize=6, frameon=False, bbox_to_anchor=(0.01, 0.07))
fig.legend(handles=h2, loc="lower left", ncol=3, fontsize=6, frameon=False, bbox_to_anchor=(0.01, -0.01), title="located events within ±3 m of the section, by stimulation (circled: injection interval)", title_fontsize=6)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT, {k: len(v) for k, v in [("pre", pre), ("gained", gai), ("lost", los)]}, "missing", [k for k in set(F.source) | set(F.obs) if k not in IV])
