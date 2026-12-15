"""Workflow flow chart (draft v1, 15 Dec 2026), in the style of the channel-model flow chart Bernard shared:
plain boxes, underlined titles, nested forward-model boxes, blue arrows, one decision diamond. No data are plotted."""
import os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch
OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e + " exists"
AR, INK, FS = "#4472c4", "#111111", 7.2
fig = plt.figure(figsize=(170/25.4, 200/25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 170); ax.set_ylim(0, 200); ax.axis("off")
def box(x, y, w, h): ax.add_patch(Rectangle((x, y), w, h, fill=False, ec=INK, lw=0.8))
def title(x, y, s): t = ax.text(x, y, s, fontsize=FS, color=INK, va="top", ha="left"); fig.canvas.draw(); bb = t.get_window_extent().transformed(ax.transData.inverted()); ax.plot([bb.x0, bb.x1], [bb.y0 - 0.2]*2, c=INK, lw=0.6)
def txt(x, y, s, ha="left", **k): ax.text(x, y, s, fontsize=FS, color=INK, va="top", ha=ha, linespacing=1.35, **k)
def arr(p, q, cs="arc3"): ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=7, color=AR, lw=0.8, connectionstyle=cs, shrinkA=0, shrinkB=0))
# top: field data -> hydro-structural model -> realisations
txt(85, 197, "field data: structure logs, fault-zone model (S1, S3),\nrepeat (pre/post) cross-hole tests (12 sources, 204 pairs)", ha="center")
arr((85, 189), (85, 184.5))
txt(85, 184, "2D hydro-structural model (borehole-plane section):\nfault zones, conditioned DFN, tunnel boundary", ha="center")
arr((85, 176), (85, 171.5))
txt(85, 171, "stochastic DFN realisations", ha="center")
# box 1: calibration
box(8, 118, 120, 46); title(10, 162, "Flow calibration (pre-stimulation, realisation screening):"); txt(10, 157.5, "2D scaling factor F (2D vs 3D; single-hole vs cross-hole scale),\nboundary distance H, feature-based misfit (floor 0.35)")
box(34, 121, 90, 23); title(36, 142, "Forward flow model (dfnhm):"); txt(36, 137.5, "pre-stimulation cross-hole tests, INJ2-4 first,\nwindowed Theis log T, log S and log Δp")
arr((70, 167.5), (60, 144.2), "arc3,rad=0.15")
# diamond
dx, dy = 128, 102
ax.add_patch(Polygon([[dx - 17, dy], [dx, dy + 10], [dx + 17, dy], [dx, dy - 10]], closed=True, fill=False, ec=INK, lw=0.8))
txt(dx, dy + 5.2, "A2 criteria\na–c met?", ha="center")
arr((110, 118), (dx - 3, dy + 8.3), "arc3,rad=0.0")
ax.annotate("", xy=(150, 169), xytext=(dx + 17, dy), arrowprops=dict(arrowstyle="-|>", color=AR, lw=0.8, mutation_scale=7, connectionstyle="angle,angleA=0,angleB=90,rad=0"))
arr((150, 169), (118, 171))
txt(152, 145, "no, revise F, H,\nboundary condition", rotation=90, ha="left")
arr((dx - 17, dy), (60, 89.5), "angle,angleA=180,angleB=90,rad=0")
txt(78, 104, "yes / best available\n(network 36; M-B, v15)", ha="left")
# box 2: kinematic stimulation
box(8, 52, 154, 37); title(10, 87, "Kinematic stimulation model (changes prescribed, geometry fixed):"); txt(10, 82.5, "aperture increment Δb on the stimulated fault segments (field-equivalent 213.5 µm),\nvariants A (1.5 m) and B (r_B); no new fractures or intersections")
box(70, 55, 88, 17); title(72, 70, "Forward flow model:"); txt(72, 65.5, "post-stimulation cross-hole tests,\nsame protocol and windows as pre")
arr((60, 52), (60, 44.5))
# box 3: connectivity
box(8, 26, 154, 18.5); title(10, 42.5, "Connectivity analysis (pre vs post):"); txt(10, 38, "critical path and backbone, invasion percolation, bottlenecks,\nboundary (tunnel) arrival time")
arr((85, 26), (85, 19.5))
# comparison
box(8, 2, 154, 17.5); title(10, 17.5, "Comparison with field observations:"); txt(10, 13, "diffusivity change (identical windows), boundary-time shift, couplings gained / lost,\nseismicity and deformation per stimulation (Villiger et al. 2020; Krietsch thesis)")
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
