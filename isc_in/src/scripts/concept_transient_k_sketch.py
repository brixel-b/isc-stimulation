"""Sketch version of the permeability-transient concept (no numbers; idealised curves; hand-drawn line style)."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#777777"; C1, C2, CS = "#1f5fc9", "#d98c1f", "#7b5ea7"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": INK})
SK = {}
def sk(arts):
    for a in (arts if isinstance(arts, list) else [arts]): a.set_sketch_params(0.6, 80, 1.6)
    return arts
fig = plt.figure(figsize=(7.0, 3.6), layout="constrained"); gs = fig.add_gridspec(2, 1, height_ratios=[4, 1], hspace=0.02)
ax = fig.add_subplot(gs[0]); sx = fig.add_subplot(gs[1], sharex=ax)
SEG = [(0, 1.0, "natural"), (1.0, 2.2, "stimulation"), (2.2, 3.2, "shut-in"), (3.2, 4.3, "residual\n(post-seismic)"), (4.3, 6.0, "long term")]
for x0, x1, name in SEG:
    if x1 < 6: [a.axvline(x1, c="0.82", lw=0.8, ls=(0, (2, 2)), zorder=0) for a in (ax, sx)]
    ax.text((x0 + x1)/2, 1.02, name, ha="center", va="bottom", fontsize=7.5, color=INK, transform=ax.get_xaxis_transform())
ax.axvspan(1.0, 2.2, color="#eef3fb", lw=0, zorder=0)
s = lambda x, x0, w: 1/(1 + np.exp(-(x - x0)/w))
def curve(k0, kinj, k1, spike, heal):
    x = np.linspace(0, 6.0, 1200); y = np.full_like(x, k0)
    up = s(x, 1.15, 0.03)
    y = k0 + (kinj - k0)*up
    y += spike*np.exp(-((x - 1.3)/0.06)**2)
    m = x >= 2.2; y[m] = k1 + (kinj - k1)*np.exp(-(x[m] - 2.2)/0.18)
    y = y - (k1 - k0)*heal*(1 - np.exp(-np.clip(x - 4.3, 0, None)/0.9))*(x > 4.3)
    return x, y
for k0, kinj, k1, spike, col, lab in ((1.0, 6.0, 3.6, 2.0, C1, "initially tight"), (3.2, 6.2, 4.6, 0.6, C2, "initially open")):
    x, y = curve(k0, kinj, k1, spike, 0); sk(ax.plot(x[x <= 4.3], y[x <= 4.3], c=col, lw=2.0, label=lab))
    m = x >= 4.3; sk(ax.plot(x[m], y[m], c=col, lw=1.4, ls=(0, (5, 3))))
    x, y = curve(k0, kinj, k1, spike, 0.7); sk(ax.plot(x[m], y[m], c=col, lw=1.2, ls=(0, (1, 2))))
# braces / arrows
def vbar(x, y0, y1, txt, side=1):
    ax.annotate("", xy=(x, y1), xytext=(x, y0), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.9))
    ax.text(x + 0.06*side, (y0 + y1)/2, txt, fontsize=7, color=INK, va="center", ha="left" if side > 0 else "right")
vbar(0.85, 1.05, 3.15, "wide\nnatural\nrange", side=-1)
vbar(3.95, 3.65, 4.55, "narrow\nresidual range")
ax.text(1.24, 7.75, "breakdown", fontsize=7, color=INK2, ha="right")
ax.text(1.42, 6.75, "lift-off caps pressure:\nall patches open alike", fontsize=7, color=INK)
ax.text(2.3, 5.4, "most opening\nrecovered", fontsize=7, color=INK)
ax.text(4.42, 4.85, "persists?", fontsize=7, color=INK2); ax.text(4.9, 1.9, "heals / seals?", fontsize=7, color=INK2)
for xm, ym, c in ((0.6, 1.0, C1), (0.6, 3.2, C2)): ax.plot(xm, ym, "o", mfc="white", mec=c, mew=1.6, ms=6, zorder=5)
for xm, ym, c in ((3.75, 3.6, C1), (3.75, 4.6, C2)): ax.plot(xm, ym, "o", mfc=c, mec="white", mew=0.8, ms=6, zorder=5)
ax.text(0.6, 0.45, "test", fontsize=6.5, color=INK2, ha="center"); ax.text(3.75, 3.05, "test", fontsize=6.5, color=INK2, ha="center")
ax.set_ylim(0, 8.3); ax.set_xlim(0, 6.0)
ax.set_yticks([]); ax.set_xticks([]); ax.set_ylabel("permeability (log)")
ax.annotate("", xy=(0, 8.3), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=0.9))
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
ax.legend(loc="upper right", fontsize=7, frameon=False, handlelength=2.2)
# seismicity envelope
x = np.linspace(0, 6, 600); r = np.where(x < 2.2, s(x, 1.2, 0.04), 0.9*np.exp(-(x - 2.2)/0.12))
r *= 1 + 0.25*np.sin(25*x)*(x < 2.2)*(r > 0.05)
sk(sx.fill_between(x, 0, r, color=CS, alpha=0.75, lw=0))
sx.text(3.3, 0.45, "seismicity stops — the permeability change remains", fontsize=7, color=INK)
sx.set_ylim(0, 1.4); sx.set_yticks([]); sx.set_xticks([]); sx.set_ylabel("seismicity", fontsize=7.5)
sx.annotate("", xy=(6.0, 0), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=0.9), annotation_clip=False)
sx.set_xlabel("time (not to scale)", fontsize=7.5)
for sp in ("top", "right", "bottom"): sx.spines[sp].set_visible(False)
fig.savefig("figS_concept_transient_k_sketch.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_concept_transient_k_sketch.pdf", bbox_inches="tight")
