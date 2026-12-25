"""v3: axis limits and labels of panel b restored (v2 set them only when pairs were cut off).
v2: common x range 0-4.5 (pairs beyond are counted in a note), stats text on a white box.
Pair bottleneck change vs simulated pair response, 9 field-like GK9o networks (25 Dec 2026; descriptive). Data out/bottleneck_e1_v2.json.
Replaces panel a of v12_bottleneck (v12 campaign model). Field medians (pooled pairs): Theis dlog D +0.35, onset +0.19.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_bottleneck_e1_v3.py -> figures_out/paper/fig_bottleneck_e1_v3.png/.pdf"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_bottleneck_e1_v3"); assert not os.path.exists(STEM + ".png")
sys.path.insert(0, os.path.dirname(WD)); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
J = json.load(open(os.path.join(EX, "out", "bottleneck_e1_v2.json"))); R, S = J["rows"], J["stats"]
ST.apply(); fig = ST.figure(152, 70); FIELD = dict(dD=0.35, don=0.19)
PAN = [("dD", "simulated Theis Δlog D of the pair", (-1.2, 1.8)), ("don", "simulated onset Δlog D$_{app}$ of the pair", (-0.8, 1.6))]
C27, CO = ST.QUAL[5], ST.QUAL[0]
for j, (k, yl, ylim) in enumerate(PAN):
    ax = ST.axes(fig, 15 + j * 74, 16, 58, 42); E = [r for r in R if k in r]
    x = np.array([r["dB"] for r in E]); y = np.array([r[k] for r in E]); s27 = np.array([r["seed"] == 27 for r in E])
    ax.axhline(0, c=ST.SPC, lw=0.6, zorder=0); ax.axvline(0, c=ST.SPC, lw=0.6, zorder=0)
    ax.scatter(x[~s27], y[~s27], s=5, c=CO, alpha=0.35, lw=0, zorder=2); ax.scatter(x[s27], y[s27], s=7, c=C27, alpha=0.9, lw=0, zorder=3)
    ed = np.array([-0.05, 0.1, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0]); xm, ym = [], []
    for a, b in zip(ed[:-1], ed[1:]):
        m = (x > a) & (x <= b)
        if m.sum() >= 5: xm.append(np.median(x[m])); ym.append(np.median(y[m]))
    ax.plot(xm, ym, "-o", c=ST.INK, ms=2.5, lw=1.0, zorder=4)
    ax.axhline(FIELD[k], c=ST.POST, lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(-0.2, 4.5); nout = int((x > 4.5).sum())
    if nout: ax.text(0.97, 0.03, f"{nout} pair{'s' if nout > 1 else ''} beyond 4.5 not shown", transform=ax.transAxes, ha='right', va='bottom', fontsize=5.2, color=ST.INK2)
    ax.set_ylim(*ylim); ax.set_xlabel("Δlog bottleneck T of the pair (widest path)"); ax.set_ylabel(yl)
    st = S[k]; ax.text(0.03, 0.97, f"ρ = {st['rho']:+.2f} (pooled, p = {ST.fmt_p(st['p'])})\nρ = {st['rho_within_median']:+.2f} (median within network)\nn = {st['n']} pairs, 9 networks",
                       transform=ax.transAxes, va="top", ha="left", fontsize=5.6, color=ST.INK, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6), zorder=6)
    ST.letter(ax, "ab"[j], dy_mm=4)
h = [Line2D([], [], ls="", marker="o", ms=3, mfc=CO, mec="none", alpha=0.6, label="8 other networks"), Line2D([], [], ls="", marker="o", ms=3, mfc=C27, mec="none", label="network 27"),
     Line2D([], [], c=ST.INK, marker="o", ms=2.5, lw=1.0, label="binned median"), Line2D([], [], c=ST.POST, lw=0.8, ls=(0, (3, 2)), label="field median (all pairs)")]
fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=5.8, bbox_to_anchor=(0.5, 0.0))
ST.save(fig, STEM)
