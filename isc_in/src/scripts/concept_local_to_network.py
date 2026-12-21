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
# ---- figure ------------------------------------------------------------------------
fig = plt.figure(figsize=(7.4, 6.4), layout="constrained")
gs = fig.add_gridspec(3, 2, width_ratios=[1.25, 1.0])
a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[1, 0], sharex=a); c = fig.add_subplot(gs[2, 0], sharex=a)
for ax in (a, b, c):
    ax.axvspan(T0, T1, color="#eef3fb", lw=0, zorder=0)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.set_yticks([])
# a. single fractures
pick_tight = np.where(near & (b0 < bc) & (b0 + DB > bc))[0][:6]; pick_open = np.where(near & (b0 > 3*bc))[0][:2]
pick_far = np.where(~near_inj & (b0 < bc*0.8))[0][:3]; pick_bg = r.choice(NF, 25, replace=False)
for i in pick_bg: a.plot(t, np.log10(Bap[:, i]), c="0.85", lw=0.5, zorder=1)
for i in pick_far: sk(a.plot(t, np.log10(Bap[:, i]), c="0.55", lw=0.9, zorder=2))
for i in pick_tight: sk(a.plot(t, np.log10(Bap[:, i]), c=TEAL, lw=1.3, zorder=3))
for i in pick_open: sk(a.plot(t, np.log10(Bap[:, i]), c=ORNG, lw=1.3, zorder=3))
a.axhline(np.log10(bc), c=INK, lw=0.9, ls=(0, (4, 2)))
a.text(9.95, np.log10(bc) - 0.04, "conductive threshold b$_c$", ha="right", va="top", fontsize=6.3, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.5))
a.text(5.2, np.log10(b0[pick_tight].max() + DB) + 0.12, "tight fractures near injection:\ncross b$_c$ and stay above", fontsize=6.2, color=TEAL, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.5))
a.text(4.1, np.log10(b0[pick_open].max()) + 0.12, "open fractures: already above b$_c$", fontsize=6.2, color=ORNG)
a.text(5.0, np.log10(b0[pick_far].min()) - 0.18, "outside the patch: unchanged", fontsize=6.2, color="0.45")
a.text((T0 + T1)/2, 1.02, "injection", transform=a.get_xaxis_transform(), ha="center", fontsize=6.8, color=INK2)
a.set_ylabel("aperture (log)\nsingle fractures"); a.set_ylim(np.log10(b0[pick_far].min()) - 0.45, np.log10(W_INJ + b0[pick_open].max()) + 0.25)
a.set_title("a.", loc="left", fontweight="bold")
# b. fraction above threshold
sk(b.plot(t, p_t, c=BLUE, lw=1.8)); b.axhline(PC, c=INK, lw=0.9, ls=(0, (4, 2)))
b.fill_between(t, 0, PC, color="#f3f3f3", lw=0, zorder=0)
b.text(9.95, PC + 0.015, "percolation threshold p$_c$", ha="right", va="bottom", fontsize=6.3)
b.text(9.95, PC - 0.02, "disconnected", ha="right", va="top", fontsize=6.3, color=INK2)
b.set_ylim(0.38, max(p_t) + 0.06); b.set_ylabel("fraction above b$_c$, p")
b.annotate("ratchet: p stays above p$_c$", xy=(7.0, p_t[-1]), xytext=(5.3, p_t[-1] + 0.12), fontsize=6.3, color=BLUE, arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6))
b.set_title("b.", loc="left", fontweight="bold")
# c. network connectivity and effective permeability
sk(c.plot(t, P_of(p_t), c=INK, lw=1.8, label="connectivity (spanning-cluster strength)"))
sk(c.plot(t, K_of(p_t)/K_of(p_t).max(), c=PURP, lw=1.5, ls=(0, (4, 1.5)), label="effective permeability (normalised)"))
c.set_ylim(-0.05, 1.1); c.set_ylabel("network")
c.text(0.15, 0.08, "no spanning\npath", fontsize=6.3, color=INK2)
c.text(6.0, P_of(p_t)[-1] + 0.07, "connected after the\nseismicity has stopped", fontsize=6.3, color=INK)
c.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, fontsize=6.1, frameon=False)
c.set_xticks([]); c.set_xlabel("time (not to scale)"); c.set_title("c.", loc="left", fontweight="bold")
for ax in (a, b): ax.tick_params(axis="x", bottom=False, labelbottom=False)
for xm, lab in ((1.0, "natural"), (6.5, "residual (post-seismic)")):
    a.text(xm, 1.02, lab, transform=a.get_xaxis_transform(), ha="center", fontsize=6.8, color=INK2)
# d. percolation curve with the same trajectory
d = fig.add_subplot(gs[0, 1]); q = np.linspace(0.3, 1.0, 400)
d.axvline(PC, c=INK2, lw=0.8, ls=(0, (3, 2))); d.axvspan(0.3, PC, color="#f3f3f3", lw=0, zorder=0)
sk(d.plot(q, P_of(q), c=INK, lw=1.6))
qs = (p_t[0], p_t.max(), p_t[-1])
pts = [(x, float(P_of(np.array(x)))) for x in qs]
d.annotate("", xy=pts[1], xytext=pts[0], arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.3, connectionstyle="arc3,rad=-0.2"))
d.annotate("", xy=pts[2], xytext=pts[1], arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.3, ls="--", connectionstyle="arc3,rad=-0.2"))
for (x, y), mk, fc in zip(pts, ("o", "v", "o"), ("white", "white", BLUE)): d.scatter(x, y, marker=mk, s=38, c=fc, edgecolor=BLUE, lw=1.3, zorder=5)
d.text(PC - 0.01, 1.03, "p$_c$", ha="right", fontsize=6.5, color=INK2)
d.set_xlim(0.3, 1.0); d.set_ylim(-0.05, 1.12); d.set_xticks([]); d.set_yticks([])
d.set_xlabel("fraction above b$_c$, p", fontsize=7); d.set_ylabel("connectivity", fontsize=7)
for sp in ("top", "right"): d.spines[sp].set_visible(False)
d.set_title("d.", loc="left", fontweight="bold")
from matplotlib.lines import Line2D as L
d.legend([L([], [], ls="", marker="o", ms=5, mfc="white", mec=BLUE, mew=1.2), L([], [], ls="", marker="v", ms=5.5, mfc="white", mec=BLUE, mew=1.2),
          L([], [], ls="", marker="o", ms=5, mfc=BLUE, mec=BLUE)], ["natural", "injection", "residual"], fontsize=6, loc="lower right", frameon=False)
e = fig.add_subplot(gs[1, 1]); f = fig.add_subplot(gs[2, 1])
draw_lattice(e, "before", "e. natural"); draw_lattice(f, "after", "f. residual")
f.text(0.5, -0.2, "teal: fractures that crossed b$_c$; orange: local closure, bypassed", transform=f.transAxes, ha="center", va="top", fontsize=5.8, color=INK2)
fig.savefig("figS_concept_local_to_network.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_concept_local_to_network.pdf", bbox_inches="tight")
