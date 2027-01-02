"""fig_xh_paths_c1_v1 (2 Jan 2027, DESCRIPTIVE; Bernard 14:50 "can you show for inj2p4"): widest (maximin) flow paths of one repeat
(pre/post) cross-hole test source, before the stimulations (state pre', before HS2) and after them (state after HS1 = GK9o2m), at the C1
reference (v16u10), default network 27 and source INJ2-4.
Responders: the field pair table out/windows/pairs.csv for that source: pre paths to intervals classed RESPONDS in the pre test, post paths to
those classed RESPONDS in the post test; "added response" = NO RESPONSE pre, RESPONDS post (fld3 = gained). Intervals outside the model
section (SBH4) are left out; "not determinable" post classes are drawn pre only and listed.
Paths: dfnhm.paths_graph.Forest on the path-map log T of the two states (out/pathmaps_v2_c1/paths_<seed>.npz: logT_pre, logT_HS1_after),
open segments only (T > 1e-14 or borehole), boreholes as wide conduits; bottleneck = lowest-log T non-borehole segment of each path.
a pre paths; b post paths (added responses in red); c change: activated (red), kept (dark grey), abandoned (blue) segments with the bottleneck of
each responder before (circle) and after (cross); d bottleneck log T before vs after per responder.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_xh_paths_c1_v1.py [--source inj2p4] [--seed 27]
   -> figures_out/paper/fig_xh_paths_<source>_s<seed>_c1_v1.png"""
import sys, json, argparse, numpy as np, pandas as pd
from pathlib import Path
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; O = EX / "out"
sys.path[:0] = [str(EX / "field_analysis"), str(EX.parent)]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from dfnhm.paths_graph import Forest
import isc_style as ST
ap = argparse.ArgumentParser(); ap.add_argument("--source", default="inj2p4"); ap.add_argument("--seed", type=int, default=27); A = ap.parse_args(); SRC, SD = A.source, A.seed
Z = np.load(O / "pathmaps_v2_c1" / f"paths_{SD}.npz", allow_pickle=False)
X = Z["nodes"]; si, sj = Z["seg_i"], Z["seg_j"]; bh = Z["bh"].astype(bool); zone = Z["zone"]; fn = [str(f) for f in Z["fnames"]]
W = {str(n): int(k) for n, k in zip(Z["well_names"], Z["well_nodes"])}; seg = np.stack([X[si], X[sj]], 1); mid = seg.mean(1); L = np.linalg.norm(X[si] - X[sj], axis=1)
lT = {"pre": Z["logT_pre"], "post": Z["logT_HS1_after"]}; F = {k: Forest(si, sj, v, bh) for k, v in lT.items()}
P = pd.read_csv(O / "windows" / "pairs.csv", encoding="utf-8"); P = P[(P.source == SRC) & P.obs.isin(list(W))]
R = {"pre": sorted(P[P.pre_class == "RESPONDS"].obs), "post": sorted(P[P.post_class == "RESPONDS"].obs)}; ADD = sorted(P[P.fld3 == "gained"].obs)
ND = sorted(P[P.post_class == "ND"].obs); lab = lambda w: w.upper()[:4] + "-" + w[-1]
paths, bns = {}, {}
for st in ("pre", "post"):
    paths[st], bns[st] = {}, {}
    for o in R[st]:
        p = F[st].path(W[SRC], W[o]); paths[st][o] = p; bns[st][o] = F[st].bottleneck(p) if p else None
mask = {st: np.zeros(len(si), bool) for st in paths}
for st in paths:
    for p in paths[st].values():
        if p: mask[st][p] = True
    mask[st] &= ~bh
new, gone, kept = mask["post"] & ~mask["pre"], mask["pre"] & ~mask["post"], mask["pre"] & mask["post"]
print("responders pre", R["pre"], "post", R["post"], "added", ADD, "post ND", ND)
print("disconnected:", {st: [o for o, p in paths[st].items() if p is None] for st in paths})
print(f"activated {L[new].sum():.1f} m, abandoned {L[gone].sum():.1f} m, kept {L[kept].sum():.1f} m")
BT = []
for o in sorted(set(R["pre"]) | set(R["post"])):
    b0, b1 = bns["pre"].get(o), bns["post"].get(o)
    BT.append(dict(obs=o, pre=(float(lT["pre"][b0]) if b0 is not None else np.nan), post=(float(lT["post"][b1]) if b1 is not None else np.nan),
                   moved=(b0 is not None and b1 is not None and b0 != b1), added=o in ADD, zone_pre=(fn[zone[b0]] if b0 is not None and zone[b0] >= 0 else "bg"),
                   zone_post=(fn[zone[b1]] if b1 is not None and zone[b1] >= 0 else "bg")))
BT = pd.DataFrame(BT); print(BT.round(2).to_string(index=False))
# view: square around all drawn paths and wells
pts = np.vstack([seg[mask["pre"] | mask["post"]].reshape(-1, 2), X[[W[SRC]] + [W[o] for o in set(R["pre"]) | set(R["post"])]]])
C0 = 0.5 * (pts.min(0) + pts.max(0)); HALF = 0.5 * float(np.max(pts.max(0) - pts.min(0))) + 3.0
ST.apply(); WF, HF = 183, 122; fig = ST.figure(WF, HF); s = 52.0; y0 = 62.0; xs = [10.0, 66.0, 122.0]
zc = {i: (ST.FAULT["S1"] if fn[i].startswith("S1") else ST.FAULT["S3"]) for i in range(len(fn))}
inv = (np.abs(mid[:, 0] - C0[0]) <= HALF + 2) & (np.abs(mid[:, 1] - C0[1]) <= HALF + 2)
def base(ax):
    ax.set_xlim(C0[0] - HALF, C0[0] + HALF); ax.set_ylim(C0[1] - HALF, C0[1] + HALF); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(seg[inv & (zone < 0) & ~bh], colors="#e6e6e6", lw=0.25, zorder=1))
    for i in range(len(fn)): ax.add_collection(LineCollection(seg[inv & (zone == i) & ~bh], colors=zc[i], lw=0.45, alpha=0.55, zorder=1))
    ax.add_collection(LineCollection(seg[bh & inv], colors="#8a8a8a", lw=0.8, zorder=2))
def wells(ax, resp, add=()):
    for o in resp:
        a_ = o in add; ax.plot(*X[W[o]], "o", ms=3.4 if a_ else 2.6, mfc=ST.POST if a_ else "white", mec=ST.INK, mew=0.6, zorder=7)
        if a_: ax.annotate(lab(o), X[W[o]], xytext=(2.5, 1.5), textcoords="offset points", fontsize=5.0, color=ST.POST, zorder=9)   # only added responses labelled (the rest crowd)
    ax.plot(*X[W[SRC]], marker="*", ms=8, mfc="#ffd400", mec="black", mew=0.5, zorder=9)
for k, (st, ttl) in enumerate((("pre", "pre\u2032 (before the stimulations)"), ("post", "after the six stimulations"))):
    ax = ST.axes(fig, xs[k], y0, s, s); base(ax)
    ax.add_collection(LineCollection(seg[mask[st]], colors="#3a3a3a", lw=1.3, zorder=4, capstyle="round"))
    if st == "post":
        for o in ADD:
            p = paths["post"].get(o)
            if p: m_ = np.zeros(len(si), bool); m_[p] = True; ax.add_collection(LineCollection(seg[m_ & ~bh], colors=ST.POST, lw=1.6, zorder=5, capstyle="round"))
    for o, b in bns[st].items():
        if b is not None: ax.plot(*mid[b], marker="o" if st == "pre" else "X", ls="none", ms=4.6, zorder=8, **(dict(mfc="none", mec=ST.PRE, mew=0.9) if st == "pre" else dict(mfc=ST.POST, mec="white", mew=0.4)))
    wells(ax, R[st], ADD if st == "post" else ())
    ax.text(0.02, 0.98, ttl, transform=ax.transAxes, ha="left", va="top", fontsize=6.0, color=ST.INK, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6))
    ax.text(0.5, -0.025, f"{len(R[st])} responding intervals" + (f", {len(ADD)} added" if st == "post" else ""), transform=ax.transAxes, ha="center", va="top", fontsize=5.6, color=ST.INK2)
    ST.letter(ax, "ab"[k], dx_mm=-6, dy_mm=0.5)
    if k == 0:
        ax.plot([C0[0] + HALF - 7, C0[0] + HALF - 2], [C0[1] - HALF + 2.5] * 2, c=ST.INK, lw=1.0, zorder=9)
        ax.text(C0[0] + HALF - 4.5, C0[1] - HALF + 3.2, "5 m", ha="center", va="bottom", fontsize=5.4, color=ST.INK)
ax = ST.axes(fig, xs[2], y0, s, s); base(ax)
ax.add_collection(LineCollection(seg[gone], colors=ST.PRE, lw=0.9, zorder=3, capstyle="round"))
ax.add_collection(LineCollection(seg[kept], colors="#3a3a3a", lw=1.3, zorder=4, capstyle="round"))
ax.add_collection(LineCollection(seg[new], colors=ST.POST, lw=1.9, zorder=5, capstyle="round"))
for st, mk, kw in (("pre", "o", dict(mfc="none", mec=ST.PRE, mew=0.9, ms=4.6)), ("post", "X", dict(mfc=ST.POST, mec="white", mew=0.4, ms=4.8))):
    for o, b in bns[st].items():
        if b is not None: ax.plot(*mid[b], marker=mk, ls="none", zorder=8, **kw)
wells(ax, sorted(set(R["pre"]) | set(R["post"])), ADD)
ax.text(0.02, 0.98, "change", transform=ax.transAxes, ha="left", va="top", fontsize=6.0, color=ST.INK, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6))
ax.text(0.5, -0.025, f"+{L[new].sum():.1f} m activated, \u2212{L[gone].sum():.1f} m abandoned\n{int(BT.moved.sum())} of {int((BT.pre.notna() & BT.post.notna()).sum())} bottlenecks moved",
        transform=ax.transAxes, ha="center", va="top", fontsize=5.6, color=ST.INK2, linespacing=1.2)
ST.letter(ax, "c", dx_mm=-6, dy_mm=0.5)
h_ = [Line2D([], [], color=ST.POST, lw=1.9, label="activated / path to an added response"), Line2D([], [], color="#3a3a3a", lw=1.3, label="path (kept)"),
      Line2D([], [], color=ST.PRE, lw=0.9, label="abandoned"), Line2D([], [], ls="none", marker="o", mfc="none", mec=ST.PRE, ms=4.6, label="bottleneck before"),
      Line2D([], [], ls="none", marker="X", mfc=ST.POST, mec="white", ms=4.8, label="bottleneck after"), Line2D([], [], ls="none", marker="*", ms=7, mfc="#ffd400", mec="black", label=f"source {lab(SRC)}"),
      Line2D([], [], ls="none", marker="o", ms=3.4, mfc=ST.POST, mec=ST.INK, label="added response")]
fig.legend(handles=h_, loc="lower left", bbox_to_anchor=(10 / WF, 46.0 / HF), ncol=4, fontsize=5.6, handletextpad=0.4, columnspacing=1.0, borderaxespad=0)
# ---- d: bottleneck log T per responder
d = ST.axes(fig, 22, 9, 150, 27); xo = np.arange(len(BT))
for i, r in BT.iterrows():
    if np.isfinite(r.pre) and np.isfinite(r.post): d.plot([i, i], [r.pre, r.post], color="#9a9a9a", lw=0.9, zorder=1)
d.plot(xo, BT.pre, "o", ms=4, mfc="none", mec=ST.PRE, mew=0.9, ls="none", label="before", zorder=2)
d.plot(xo, BT.post, "X", ms=4.6, mfc=ST.POST, mec="white", mew=0.4, ls="none", label="after", zorder=3)
d.set_xticks(xo); d.set_xticklabels([lab(o) + ("\n(added)" if a_ else "") for o, a_ in zip(BT.obs, BT.added)], fontsize=5.6); d.tick_params(labelsize=6)
for tl, a_ in zip(d.get_xticklabels(), BT.added): tl.set_color(ST.POST if a_ else ST.INK)
d.set_ylabel("bottleneck log\u2081\u2080 T", fontsize=6.3); d.legend(loc="upper right", fontsize=5.6, ncol=2, borderaxespad=0.2); d.set_xlim(-0.6, len(BT) - 0.4)
lo, hi = np.nanmin(BT[["pre", "post"]].values), np.nanmax(BT[["pre", "post"]].values); d.set_ylim(lo - 0.4, hi + 0.9); ST.letter(d, "d", dx_mm=-15)
# Shows: Network 27 at C1, source INJ2-4: widest paths to the field responders before the stimulations, after them, and the change (activated, kept, abandoned; bottlenecks before and after), with bottleneck log T per responder before vs after.
# Methods:
# 1. States: path-map log T of pre' and of the state after HS1 (= GK9o2m), pathmaps_v2_c1, v16u10 at C1 (+3.5/H20/line1).
# 2. Responders: field classes of the pre and post cross-hole tests from INJ2-4 (out/windows/pairs.csv); added = no response pre, response post; intervals outside the section left out.
# 3. Paths: maximum spanning forest on log T over open segments (T > 1e-14 or borehole; boreholes weighted as wide conduits), deterministic ties; bottleneck = lowest-log T non-borehole segment on each path.
# 4. Activated = non-borehole segments on a post path and on no pre path; abandoned = the reverse.
ST.save(fig, str(ROOT / "figures_out" / "paper" / f"fig_xh_paths_{SRC}_s{SD}_c1_v1"))
