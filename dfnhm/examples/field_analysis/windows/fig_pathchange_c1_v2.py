"""fig_pathchange_c1_v2 (2 Jan 2027) = v1 with the per-map numbers under each map (in v1 their boxes hid bottlenecks and responders near
the lower edge), round line caps (paths looked dotted), stronger fault-zone tint, one letter for the maps. fig_pathchange_c1_v1 (2 Jan 2027, DESCRIPTIVE; Bernard 14:44 "plot some pre and post and show which flow paths became activated and
where the bottlenecks were"): for one network at the C1 reference (v16u10, default network 27, the only field-like network at C1), one map
per stimulation in field order, from the frozen path maps out/pathmaps_v2_c1 (widest = maximin paths on log T from the stimulated interval
to each interval that responded in the field during that stimulation; boreholes as open conduits; bottleneck = lowest-log T non-borehole
segment of each path, ties by log T rounded to 9 decimals then segment id).
Each map: network (light grey), fault zones S1 / S3 (faint orange / green), boreholes (dark grey); path segments used both before and after
the step (dark grey), used only after the step = newly activated (red), used only before = abandoned (blue, thin); bottleneck of each path
before (open blue circle) and after (red cross); stimulated interval (star); responding intervals (labelled dots).
Bottom panel: per stimulation, the length of newly activated and abandoned path segments, and the share of bottlenecks that moved.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_pathchange_c1_v1.py [--seed 27] -> figures_out/paper/fig_pathchange_s<seed>_c1_v1.png"""
import sys, json, argparse, numpy as np
from pathlib import Path
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; O = EX / "out"
sys.path[:0] = [str(EX / "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import isc_style as ST
ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, default=27); A = ap.parse_args(); SD = A.seed
PM = O / "pathmaps_v2_c1"; Z = np.load(PM / f"paths_{SD}.npz", allow_pickle=False); S = json.loads((PM / "summary.json").read_text(encoding="utf-8"))["per_network"][str(SD)]
X = Z["nodes"]; si, sj = Z["seg_i"], Z["seg_j"]; bh = Z["bh"].astype(bool); zone = Z["zone"]; fn = [str(f) for f in Z["fnames"]]
W = {str(n): int(k) for n, k in zip(Z["well_names"], Z["well_nodes"])}; seg = np.stack([X[si], X[sj]], 1); mid = seg.mean(1)
L = np.linalg.norm(X[si] - X[sj], axis=1); ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
C0 = np.array([81.0, 88.5]); HALF = 24.0
lab = lambda w: w.upper()[:4] + "-" + w[-1]

# ---- numbers drawn
rows = []
for h in ORDER:
    pb, pa = Z[f"path_{h}_before"].astype(bool) & ~bh, Z[f"path_{h}_after"].astype(bool) & ~bh
    bb, ba = S[f"{h}_before"]["bottlenecks"], S[f"{h}_after"]["bottlenecks"]; common = sorted(set(bb) & set(ba))
    moved = sum(bb[r]["seg"] != ba[r]["seg"] for r in common)
    rows.append(dict(hs=h, new_m=float(L[pa & ~pb].sum()), gone_m=float(L[pb & ~pa].sum()), kept_m=float(L[pa & pb].sum()), n_bn=len(common), moved=moved,
                     dlogT_bn=float(np.median([ba[r]["logT"] - bb[r]["logT"] for r in common])) if common else np.nan))
for r in rows: print(r)

ST.apply(); WF, HF = 183, 178; fig = ST.figure(WF, HF); s = 50.0; gx, gy = 9.5, 11.0; x0, y0 = 10.0, 60.0
zc = {i: (ST.FAULT["S1"] if fn[i].startswith("S1") else ST.FAULT["S3"]) for i in range(len(fn))}
for k, h in enumerate(ORDER):
    r_, c_ = divmod(k, 3); ax = ST.axes(fig, x0 + c_ * (s + gx), y0 + (1 - r_) * (s + gy), s, s)
    ax.set_xlim(C0[0] - HALF, C0[0] + HALF); ax.set_ylim(C0[1] - HALF, C0[1] + HALF); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    inv = (np.abs(mid[:, 0] - C0[0]) <= HALF + 2) & (np.abs(mid[:, 1] - C0[1]) <= HALF + 2)
    ax.add_collection(LineCollection(seg[inv & (zone < 0) & ~bh], colors="#e6e6e6", lw=0.25, zorder=1))
    for i in range(len(fn)):
        m = inv & (zone == i) & ~bh; ax.add_collection(LineCollection(seg[m], colors=zc[i], lw=0.45, alpha=0.55, zorder=1))
    ax.add_collection(LineCollection(seg[bh & inv], colors="#8a8a8a", lw=0.8, zorder=2))
    pb, pa = Z[f"path_{h}_before"].astype(bool) & ~bh, Z[f"path_{h}_after"].astype(bool) & ~bh
    ax.add_collection(LineCollection(seg[pb & ~pa], colors=ST.PRE, lw=0.9, zorder=3, capstyle="round"))
    ax.add_collection(LineCollection(seg[pa & pb], colors="#3a3a3a", lw=1.3, zorder=4, capstyle="round"))
    ax.add_collection(LineCollection(seg[pa & ~pb], colors=ST.POST, lw=1.9, zorder=5, capstyle="round"))
    src = S[f"{h}_after"]["source"]; resp = S[f"{h}_after"]["responders"]
    for rsp in resp:
        p = X[W[rsp]]; ax.plot(*p, "o", ms=2.6, mfc="white", mec=ST.INK, mew=0.6, zorder=7)
    for tag, mk, kw in (("before", "o", dict(mfc="none", mec=ST.PRE, mew=0.9, ms=5.0)), ("after", "X", dict(mfc=ST.POST, mec="white", mew=0.4, ms=5.2))):
        for rsp, b in S[f"{h}_{tag}"]["bottlenecks"].items():
            ax.plot(*mid[b["seg"]], marker=mk, ls="none", zorder=8, **kw)
    ax.plot(*X[W[src]], marker="*", ms=8, mfc="#ffd400", mec="black", mew=0.5, zorder=9)
    rw = rows[k]
    ax.text(0.02, 0.98, f"{k + 1}. {h} from {lab(src)}", transform=ax.transAxes, ha="left", va="top", fontsize=6.2, color=ST.INK,
            bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.6))
    ax.text(0.5, -0.025, f"+{rw['new_m']:.1f} m activated, \u2212{rw['gone_m']:.1f} m abandoned\n{rw['moved']} of {rw['n_bn']} bottlenecks moved",
            transform=ax.transAxes, ha="center", va="top", fontsize=5.4, color=ST.INK2, linespacing=1.2)
    if k == 0:
        ax.plot([C0[0] + HALF - 7, C0[0] + HALF - 2], [C0[1] - HALF + 2.5] * 2, c=ST.INK, lw=1.0, zorder=9)
        ax.text(C0[0] + HALF - 4.5, C0[1] - HALF + 3.2, "5 m", ha="center", va="bottom", fontsize=5.4, color=ST.INK)
    if k == 0: ST.letter(ax, "a", dx_mm=-8, dy_mm=0.5)
h_ = [Line2D([], [], color=ST.POST, lw=1.9, label="path activated by the step"), Line2D([], [], color="#3a3a3a", lw=1.3, label="path used before and after"),
      Line2D([], [], color=ST.PRE, lw=0.9, label="path abandoned"), Line2D([], [], ls="none", marker="o", mfc="none", mec=ST.PRE, ms=5, label="bottleneck before"),
      Line2D([], [], ls="none", marker="X", mfc=ST.POST, mec="white", ms=5.2, label="bottleneck after"), Line2D([], [], ls="none", marker="*", ms=7, mfc="#ffd400", mec="black", label="stimulated interval"),
      Line2D([], [], ls="none", marker="o", ms=3, mfc="white", mec=ST.INK, label="responding interval"), Line2D([], [], color=ST.FAULT["S1"], lw=1.2, alpha=0.5, label="S1 zone"),
      Line2D([], [], color=ST.FAULT["S3"], lw=1.2, alpha=0.5, label="S3 zone"), Line2D([], [], color="#8a8a8a", lw=0.9, label="borehole")]
fig.legend(handles=h_, loc="lower left", bbox_to_anchor=(10 / WF, 45.5 / HF), ncol=5, fontsize=5.6, handletextpad=0.4, columnspacing=1.0, borderaxespad=0)
# ---- c: lengths per stimulation
c = ST.axes(fig, 20, 9, 74, 27); xh = np.arange(6)
c.bar(xh - 0.18, [r["new_m"] for r in rows], width=0.34, color=ST.POST, label="activated")
c.bar(xh + 0.18, [r["gone_m"] for r in rows], width=0.34, color=ST.PRE, label="abandoned")
c.set_xticks(xh); c.set_xticklabels(ORDER, fontsize=6); c.set_ylabel("path length (m)", fontsize=6.3); c.tick_params(labelsize=6)
c.legend(loc="upper left", fontsize=5.6, ncol=2, borderaxespad=0.2); c.set_ylim(0, max(max(r["new_m"], r["gone_m"]) for r in rows) * 1.35 + 1); ST.letter(c, "b", dx_mm=-12)
d = ST.axes(fig, 116, 9, 60, 27)
d.bar(xh, [r["moved"] / r["n_bn"] if r["n_bn"] else 0 for r in rows], width=0.55, color="#6b6b6b")
for x_, r in zip(xh, rows): d.text(x_, (r["moved"] / r["n_bn"] if r["n_bn"] else 0) + 0.03, f"{r['moved']}/{r['n_bn']}", ha="center", va="bottom", fontsize=5.4, color=ST.INK2)
d.set_xticks(xh); d.set_xticklabels(ORDER, fontsize=6); d.set_ylim(0, 1.25); d.set_yticks([0, 0.5, 1]); d.set_ylabel("share of bottlenecks\nthat moved", fontsize=6.3); d.tick_params(labelsize=6)
ST.letter(d, "c", dx_mm=-13)
# Shows: Network 27 at C1: six maps (one per stimulation) of widest paths from the stimulated interval to the field responders, before vs after the step, with activated, kept and abandoned path segments and bottleneck positions; bars of activated and abandoned length and share of bottlenecks that moved per stimulation.
# Changed: numbers under each map, round caps, stronger zone tint, letters a (maps), b, c (bars).
# Methods:
# 1. Path maps from pathmaps_v2_c1 (v16u10, C1 +3.5/H20/line1, step states of scen_gk9_v30_seq): maximin paths on log T from the stimulated interval to each interval the field classed as responding during that stimulation, in the state before and after the step.
# 2. Activated = non-borehole segments on a path after the step and on none before; abandoned = the reverse; kept = on both.
# 3. Bottleneck = lowest-log T non-borehole segment of each path (ties by log T rounded to 9 decimals, then segment id), drawn at its midpoint; "moved" = a different segment after the step, over the responders present in both states.
# 4. View: 48 m square around (81, 88.5) in the section plane.
ST.save(fig, str(ROOT / "figures_out" / "paper" / f"fig_pathchange_s{SD}_c1_v2"))
