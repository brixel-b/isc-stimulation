"""Concept: transient single-fracture opening -> threshold crossings -> irreversible network connectivity (percolation).
Left (shared time axis): a. aperture of individual fractures vs time with conductive threshold b_c; b. fraction p(t) above b_c vs p_c;
c. network connectivity and effective permeability vs time. Right: d. percolation curve with the same trajectory; e-f. lattice before/after."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
src = open("scripts/concept_percolation.py").read().split("# ---------------- figure ----------------")[0]
exec(src)                                             # lattice helpers: U, draw_lattice, PC, colours, sk
INK, INK2 = "#222222", "#777777"; BLUE, ORNG, TEAL, RED, PURP = "#1f5fc9", "#d98c1f", "#1b9e77", "#d95f02", "#7b5ea7"
# ---- ensemble of fractures --------------------------------------------------------
r = np.random.default_rng(4); NF = 600
b0 = r.lognormal(np.log(30), 0.75, NF)                # µm
u_ = r.uniform(size=NF); near_inj = u_ < 0.60; near = u_ < 0.40   # pressurised during injection / retaining opening
bc = np.quantile(b0, 1 - 0.47)                        # threshold so that p_natural = 0.47 (just below p_c = 0.5)
t = np.linspace(0, 10, 1200); s = lambda x, x0, w: 1/(1 + np.exp(-(x - x0)/w)); T0, T1 = 2.0, 3.8
W_INJ, DB = 160.0, 15.0                               # transient opening during injection; retained increment (µm)
def w(t, db):                                         # opening history of a fracture in the patch
    y = W_INJ*s(t, T0 + 0.15, 0.06); m = t >= T1; y[m] = db + (W_INJ - db)*np.exp(-(t[m] - T1)/0.35); return y
Bap = b0[None, :] + np.outer(w(t, DB), near.astype(float)) + np.outer(w(t, 0.0), (near_inj & ~near).astype(float))
p_t = (Bap > bc).mean(1)
P_of = lambda q: np.where(q > PC, ((np.clip(q, PC, 1) - PC)/(1 - PC))**0.2, 0.0)
K_of = lambda q: np.where(q > PC, ((np.clip(q, PC, 1) - PC)/(1 - PC))**1.3, 0.0)
print("p natural %.2f, injection %.2f, residual %.2f" % (p_t[0], p_t.max(), p_t[-1]))

# ---- figure: merged panel (a+b+c) + percolation (d) + lattice (e-f) ---------------------------
from matplotlib.colors import LinearSegmentedColormap
fig = plt.figure(figsize=(7.4, 6.2), layout="constrained")
G = fig.add_gridspec(2, 1, height_ratios=[1.25, 0.85]); gt = G[0].subgridspec(1, 2, width_ratios=[1.45, 1.0]); gb = G[1].subgridspec(1, 2)
a = fig.add_subplot(gt[0, 0])
a.axvspan(T0, T1, color="#eef3fb", lw=0, zorder=0)
pick_tight = np.where(near & (b0 < bc) & (b0 + DB > bc))[0][:6]; pick_open = np.where(near & (b0 > 3*bc))[0][:2]
pick_far = np.where(~near_inj & (b0 < bc*0.8))[0][:3]; pick_bg = r.choice(NF, 30, replace=False)
for i in pick_bg: a.plot(t, np.log10(Bap[:, i]), c="0.86", lw=0.5, zorder=1)
for i in pick_far: sk(a.plot(t, np.log10(Bap[:, i]), c="0.55", lw=0.9, zorder=2))
for i in pick_tight: sk(a.plot(t, np.log10(Bap[:, i]), c=TEAL, lw=1.4, zorder=3))
for i in pick_open: sk(a.plot(t, np.log10(Bap[:, i]), c=ORNG, lw=1.4, zorder=3))
lbc = np.log10(bc); a.axhline(lbc, c=INK, lw=0.9, ls=(0, (4, 2)), zorder=2.5)
ylo = np.log10(b0[pick_far].min()) - 0.3; yhi = np.log10(W_INJ + b0[pick_open].max()) + 0.62
# network-state band (connectivity from p(t)) across the top of the panel
cm = LinearSegmentedColormap.from_list("conn", ["#e9e9e9", "#9fc0ea", BLUE])
band = P_of(p_t)[None, :]; y0b, y1b = yhi - 0.26, yhi - 0.1
a.imshow(band, extent=(t[0], t[-1], y0b, y1b), aspect="auto", cmap=cm, vmin=0, vmax=1, zorder=4, interpolation="bilinear")
a.text(t[0] - 0.08, (y0b + y1b)/2, "network", ha="right", va="center", fontsize=6.5, color=INK)
lab = {0: ("p = %.2f < p$_c$\ndisconnected" % p_t[0], 1.0), 1: ("p = %.2f\nwell connected" % p_t.max(), (T0 + T1)/2), 2: ("p = %.2f > p$_c$\nstays connected" % p_t[-1], 7.2)}
for k, (txt, xm) in lab.items():
    a.text(xm, y0b - 0.06, txt, ha="center", va="top", fontsize=6.2, color=(INK2 if k == 0 else BLUE))
# annotations
a.text(9.95, lbc - 0.04, "conductive threshold b$_c$", ha="right", va="top", fontsize=6.3, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.5))
a.text(5.0, np.log10(b0[pick_tight].max() + DB) + 0.1, "tight fractures near injection:\ncross b$_c$ and stay above → new connections", fontsize=6.2, color=TEAL,
       bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.5))
a.text(4.0, np.log10(b0[pick_open].max()) + 0.1, "open fractures (backbone): already above b$_c$", fontsize=6.2, color=ORNG)
a.text(5.0, np.log10(b0[pick_far].min()) - 0.12, "outside the patch: unchanged", fontsize=6.2, color="0.45")

for xm, txt in ((1.0, "natural"), ((T0 + T1)/2, "injection"), (6.5, "residual (post-seismic)")):
    a.text(xm, 1.01, txt, transform=a.get_xaxis_transform(), ha="center", va="bottom", fontsize=7, color=INK)
a.set_ylim(ylo, yhi); a.set_xlim(0, 10); a.set_yticks([]); a.set_xticks([])
a.set_ylabel("single-fracture aperture (log)"); a.set_xlabel("time (not to scale)")
for sp in ("top", "right"): a.spines[sp].set_visible(False)
a.set_title("a.", loc="left", fontweight="bold", pad=14)
# d. percolation curve
d = fig.add_subplot(gt[0, 1]); q = np.linspace(0.3, 1.0, 400)
d.axvline(PC, c=INK2, lw=0.8, ls=(0, (3, 2))); d.axvspan(0.3, PC, color="#f3f3f3", lw=0, zorder=0)
sk(d.plot(q, P_of(q), c=INK, lw=1.6))
pts = [(x, float(P_of(np.array(x)))) for x in (p_t[0], p_t.max(), p_t[-1])]
d.annotate("", xy=pts[1], xytext=pts[0], arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.3, connectionstyle="arc3,rad=-0.2"))
d.annotate("", xy=pts[2], xytext=pts[1], arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.3, ls="--", connectionstyle="arc3,rad=-0.2"))
for (x, y), mk, fc in zip(pts, ("o", "v", "o"), ("white", "white", BLUE)): d.scatter(x, y, marker=mk, s=38, c=fc, edgecolor=BLUE, lw=1.3, zorder=5)
# backbone sub-network: already far above p_c, small change (schematic, as in figS_concept_percolation)
pb = [(x, float(P_of(np.array(x)))) for x in (0.87, 0.96, 0.89)]
d.annotate("", xy=pb[1], xytext=pb[0], arrowprops=dict(arrowstyle="->", color=ORNG, lw=1.3, connectionstyle="arc3,rad=-0.3"))
d.annotate("", xy=pb[2], xytext=pb[1], arrowprops=dict(arrowstyle="->", color=ORNG, lw=1.3, ls="--", connectionstyle="arc3,rad=-0.3"))
for (x, y), mk, fc in zip(pb, ("o", "v", "o"), ("white", "white", ORNG)): d.scatter(x, y, marker=mk, s=38, c=fc, edgecolor=ORNG, lw=1.3, zorder=5)
d.text(0.88, 1.02, "backbone: far above p$_c$,\nsmall change", ha="center", fontsize=6.2, color=ORNG)
d.text(0.62, 0.35, "marginal fractures:\ncross p$_c$, irreversible", ha="left", fontsize=6.2, color=BLUE)
d.text(PC - 0.01, 1.03, "p$_c$", ha="right", fontsize=6.5, color=INK2)
d.set_xlim(0.3, 1.0); d.set_ylim(-0.05, 1.22); d.set_xticks([]); d.set_yticks([])
d.set_xlabel("fraction above b$_c$, p", fontsize=7); d.set_ylabel("network connectivity", fontsize=7)
for sp in ("top", "right"): d.spines[sp].set_visible(False)
d.set_title("b.", loc="left", fontweight="bold")
from matplotlib.lines import Line2D as L
d.legend([L([], [], ls="", marker="o", ms=5, mfc="white", mec=INK, mew=1.2), L([], [], ls="", marker="v", ms=5.5, mfc="white", mec=INK, mew=1.2),
          L([], [], ls="", marker="o", ms=5, mfc=INK, mec=INK)], ["natural", "injection", "residual"], fontsize=6, loc="lower right", frameon=False)
e = fig.add_subplot(gb[0, 0]); f = fig.add_subplot(gb[0, 1])
draw_lattice(e, "before", "c. natural"); draw_lattice(f, "after", "d. residual")
f.text(0.5, -0.17, "teal: fractures that crossed b$_c$; orange: local closure, bypassed", transform=f.transAxes, ha="center", va="top", fontsize=5.8, color=INK2)
fig.savefig("figS_concept_local_to_network_merged.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_concept_local_to_network_merged.pdf", bbox_inches="tight")
