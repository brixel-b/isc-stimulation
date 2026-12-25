"""v3: legend of e outside the axes (v2: a network line ran through it), larger legend markers; same data.
v2: panels shifted right (v1: y label of a off the figure); same data.
Scaling-shift sensitivity (25 Dec 2026; display of the pre-registered test shift_prereg.md, tags shift-prereg/results-20261225).
a-d: pooled GK9o signatures vs shift (median over the 9 field-like networks, bar = network-bootstrap 95 % CI; s3 = median over networks),
     grey band = registered pass range (half to double the +3.0 value), dashed = field value. e: per network, onset gain vs storage change
     at each shift (lines join the same network; network 27 highlighted). f: K9o bridge types per shift (shift_bridges_v2).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_shift_v1.py -> figures_out/paper/fig_shift_v1.png"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_shift_v3"); assert not os.path.exists(STEM + ".png")
sys.path.insert(0, os.path.dirname(WD)); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
SH = ["2.5", "3.0", "3.5"]; XS = [2.5, 3.0, 3.5]
SUM = {"2.5": "scen_shift2.5_v26/gk9_summary.json", "3.0": "gk9_summary_v1.json", "3.5": "scen_shift3.5_v26/gk9_summary.json"}
J = {s: json.load(open(os.path.join(EX, "out", f))) for s, f in SUM.items()}; BR = json.load(open(os.path.join(EX, "out", "shift_bridges_v2.json")))
FIELD = J["3.0"]["field"]; C27, CO = ST.QUAL[5], ST.QUAL[0]
ST.apply(); W, H = 180, 118; fig = ST.figure(W, H)
MEAS = [("dS", "Δlog S$_{app}$", True), ("dDapp", "onset Δlog D$_{app}$", True), ("s3_median_networks", "S1-vs-S3 contrast s3", True), ("dD", "Theis Δlog D", False)]
for j, (k, lab, reg) in enumerate(MEAS):
    ax = ST.axes(fig, 17 + j * 42, 70, 31, 36); P = [J[s]["pooled"]["GK9o"][k] for s in SH]
    y = [p["median"] if isinstance(p, dict) else p for p in P]; b = y[1]
    if reg: ax.axhspan(min(b / 2, b * 2), max(b / 2, b * 2), color="#e6e6e6", lw=0, zorder=0)
    fk = {"dS": "dS", "dDapp": "dDapp", "s3_median_networks": "s3", "dD": "dD"}[k]; ax.axhline(FIELD[fk], c=ST.POST, lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax.axhline(0, c=ST.SPC, lw=0.5, zorder=1)
    for x, p, v in zip(XS, P, y):
        if isinstance(p, dict): ax.plot([x, x], p["ci"], c=ST.INK, lw=0.8, zorder=2)
        ok = (not reg) or (v * np.sign(b) > 0 and 0.5 <= v / b <= 2)
        ax.plot(x, v, "o", ms=4.2, mfc=ST.INK if ok else "white", mec=ST.INK, mew=0.9, zorder=3)
    ax.set_xticks(XS); ax.set_xticklabels(["+2.5", "+3.0", "+3.5"]); ax.set_xlim(2.25, 3.75); ax.set_title(lab, fontsize=6.4, pad=3)
    if j == 0: ax.set_ylabel("pooled change (GK9o)")
    ax.set_xlabel("shift (log T)"); ST.letter(ax, "abcd"[j], dx_mm=-8, dy_mm=2)
# e trade-off
ax = ST.axes(fig, 17, 14, 52, 40); NW = {s: {r["seed"]: r for r in J[s]["networks"] if r["state"] == "GK9o"} for s in SH}; mk = {"2.5": "v", "3.0": "o", "3.5": "^"}
for sd in NW["3.0"]:
    xs = [NW[s][sd]["dS"] for s in SH]; ys = [NW[s][sd]["dDapp"] for s in SH]; c = C27 if sd == 27 else CO
    ax.plot(xs, ys, "-", c=c, lw=0.6 if sd != 27 else 1.1, alpha=0.6 if sd != 27 else 1, zorder=2)
    for s, x, yv in zip(SH, xs, ys): ax.plot(x, yv, mk[s], ms=3.2 if sd != 27 else 4.2, mfc=c, mec="white", mew=0.3, zorder=3)
ax.plot(FIELD["dS"], FIELD["dDapp"], "*", ms=9, mfc=ST.POST, mec="white", mew=0.5, zorder=4)
ax.axhline(0, c=ST.SPC, lw=0.5); ax.axvline(0, c=ST.SPC, lw=0.5); ax.set_xlabel("Δlog S$_{app}$ (per network, GK9o)"); ax.set_ylabel("onset Δlog D$_{app}$")
ax.legend(handles=[Line2D([], [], ls="", marker=mk[s], ms=4.5, mfc=ST.INK2, mec="white", label=f"+{s}") for s in SH] + [Line2D([], [], c=C27, lw=1.1, label="network 27"), Line2D([], [], ls="", marker="*", ms=7, mfc=ST.POST, mec="white", label="field")],
          loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=5.2, frameon=False, ncol=1, handlelength=1.4)
ST.letter(ax, "e", dx_mm=-8, dy_mm=2)
# f bridge types
ax = ST.axes(fig, 98, 14, 40, 40); TY = [("within S3", ST.FAULT["S3"] if hasattr(ST, "FAULT") else "#2e8b3a"), ("within S1", "#e66101"), ("S1-S3 link", "#8c6bb1"), ("background", "#bdbdbd")]
for i, s in enumerate(SH):
    c = BR[s]["counts"]; tot = sum(c.values()); bot = 0
    for t, col in TY:
        v = c.get(t, 0) / tot; ax.bar(i, v, 0.6, bottom=bot, color=col, edgecolor="white", lw=0.4); bot += v
ax.set_xticks(range(3)); ax.set_xticklabels(["+2.5", "+3.0", "+3.5"]); ax.set_ylim(0, 1); ax.set_ylabel("share of K9o bridges"); ax.set_xlabel("shift (log T)")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=col) for _, col in TY], labels=[t for t, _ in TY], loc="center left", bbox_to_anchor=(1.03, 0.5), fontsize=5.4, frameon=False)
ST.letter(ax, "f", dx_mm=-8, dy_mm=2)
fig.text(17 / W, (H - 2) / H, "Pooled over the 9 field-like networks, all rules re-applied at each shift. Filled: inside the registered pass range (grey); open: outside. Dashed red: field value.", fontsize=5.4, color=ST.INK2, va="top")
ST.save(fig, STEM)
