"""fig_bneck_checks_v1 (2 Jan 2027, figure of the pre-registered checks 1-3, bneck_checks_prereg.md + amend1; v16u9 at C0, networks 27,
199, 218, 247, 206 connected pair-states): (a) share of the two-point flow that passes the bottleneck (maximin) bond, before and after each
step; (b) change in pair conductance when T x 10 on the bottleneck, on the path's median segment, or on a nearby off-path segment;
(c) share of each step's change in pair conductance carried by the widest path alone. Input (frozen): out/bneck_checks_v1_s123/pairs.csv.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_bneck_checks_v1.py -> figures_out/paper/fig_bneck_checks_v1.png"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path[:0] = [str(WD.parent), str(ROOT)]
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import isc_style as S
from paths import OUT, FIG

D = OUT / "bneck_checks_v1_s123"; P = pd.read_csv(D / "pairs.csv"); SM = json.loads((D / "summary.json").read_text(encoding="utf-8"))
NETS = [27, 199, 218, 247]; FLOOR = 1e-4   # C_eff resolution: worst two-end mismatch 1.3e-4 relative (QC) -> changes below 1e-4 decades unresolved
print("median f", round(float(P.f_bn.median()), 3), "| median S bn/med/off", [round(float(P[c].median()), 5) for c in ("S_bn", "S_med", "S_off")],
      "| below floor", {c: int((P[c] < FLOOR).sum()) for c in ("S_bn", "S_med", "S_off")}, "| share median", round(float(P.share_path.median()), 3), int(P.share_path.notna().sum()))
assert abs(float(P.f_bn.median()) - SM["check2"]["median_f"]) < 1e-12 and abs(float(P.S_bn.median()) - SM["check3"]["median_S_bn"]) < 1e-12

# Shows: Bottleneck checks: three strip plots over 4 networks and 206 pair-states. Flow through the bottleneck has median share 0.78 (bar 0.8); widening it tenfold raises pair conductance by a median 0.057 decades, far above the path-median and off-path controls but below the 0.5 bar; the widest path carries a median 0.99 of each step's conductance change.
# Methods:
# 1. Pairs: stimulated interval to each interval that responded hydraulically during that stimulation (hs_monitor_v4), before and after each step; v16u9 at C0; 10 disconnected pair-states excluded (amendment 1).
# 2. Bottleneck: lowest-T non-borehole segment on the maximum spanning tree path (log T), boreholes as wide conduits, ties by rounded log T then segment id.
# 3. Two-point steady solve (head 1 at source, 0 at responder, no-flow edge), every solve QC-gated; f = |flow in bottleneck| / pair conductance.
# 4. (b) Change in log10 pair conductance for T x 10 on one segment; values below 1e-4 decades (solver resolution) drawn at the floor, open.
# 5. (c) Only the path's segments set to their after-step T; share = that change / the full step change (steps with |change| >= 0.05 decades).
# 6. Bars: median; dashed lines: the registered thresholds (0.8 in a, 0.5 in b).
S.apply()
fig = S.figure(183, 66)
ax1 = S.axes(fig, 14, 17, 50, 42); ax2 = S.axes(fig, 80, 17, 44, 42); ax3 = S.axes(fig, 141, 17, 38, 42)
for i, n in enumerate(NETS):
    for dx, tag, c in ((-0.17, "before", S.PRE), (0.17, "after", S.POST)):
        v = P[(P.seed == n) & (P.tag == tag)].f_bn.values; x = i + dx + np.linspace(-0.09, 0.09, len(v))
        ax1.plot(x, v, "o", ms=2.0, mec=c, mfc="none", mew=0.5)
        ax1.plot([i + dx - 0.12, i + dx + 0.12], [np.median(v)] * 2, color="black", lw=1.2)
ax1.axhline(0.8, color=S.INK2, lw=0.8, ls=(0, (4, 2))); ax1.set_ylim(0, 1.04); ax1.set_xlim(-0.6, 3.6)
ax1.set_xticks(range(4)); ax1.set_xticklabels([str(n) for n in NETS]); ax1.set_xlabel("network")
ax1.set_ylabel("share of pair flow through\nthe bottleneck bond")
ax1.plot([], [], "o", ms=2.5, mec=S.PRE, mfc="none", label="before step"); ax1.plot([], [], "o", ms=2.5, mec=S.POST, mfc="none", label="after step")
ax1.legend(loc="lower left", fontsize=5.6, handletextpad=0.2, borderaxespad=0.2)
labs = [("S_bn", "bottleneck"), ("S_med", "path\nmedian seg."), ("S_off", "off-path\n(≤5 m)")]
for i, (c, l) in enumerate(labs):
    v = P[c].values; lo = v < FLOOR; x = i + np.linspace(-0.25, 0.25, len(v))
    ax2.plot(x[~lo], v[~lo], "o", ms=1.8, mec=S.INK, mfc="none", mew=0.45)
    ax2.plot(x[lo], np.full(lo.sum(), FLOOR), "o", ms=1.8, mec="#aaaaaa", mfc="none", mew=0.45)
    ax2.plot([i - 0.3, i + 0.3], [max(np.median(v), FLOOR)] * 2, color="black", lw=1.2)
    ax2.text(i, 1.35, f"{int(lo.sum())}\n< 10$^{{-4}}$" if lo.sum() else "", fontsize=5.6, ha="center", va="bottom", color=S.INK2)
ax2.set_yscale("log"); ax2.set_ylim(6e-5, 8); ax2.axhline(0.5, color=S.INK2, lw=0.8, ls=(0, (4, 2)))
ax2.set_xticks(range(3)); ax2.set_xticklabels([l for _, l in labs]); ax2.set_xlim(-0.6, 2.6)
ax2.set_ylabel("Δlog$_{10}$ pair conductance\nfor T × 10 on one segment")
for i, n in enumerate(NETS):
    v = P[(P.seed == n)].share_path.dropna().values; x = i + np.linspace(-0.2, 0.2, len(v))
    ax3.plot(x, v, "o", ms=2.0, mec=S.INK, mfc="none", mew=0.5)
    if len(v): ax3.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color="black", lw=1.2)
ax3.set_ylim(0, 1.08); ax3.set_xlim(-0.6, 3.6); ax3.set_xticks(range(4)); ax3.set_xticklabels([str(n) for n in NETS]); ax3.set_xlabel("network")
ax3.set_ylabel("share of step's conductance\nchange carried by the path")
for a, l in ((ax1, "a"), (ax2, "b"), (ax3, "c")): S.letter(a, l, dx_mm=-13)
S.save(fig, str(FIG / "fig_bneck_checks_v1")); plt.close(fig)
