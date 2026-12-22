"""Per-source version of fig_flow_channels_v3.py (22 Dec 2026, descriptive): same figure for any source interval, given as argument.
usage: python3 fig_flow_channels_src_v1.py inj1p4  -> figures_out/paper/fig_flow_channels_inj1p4_v1.png/.pdf, out/flow_channels_inj1p4_v1.json
v3 note: frame widened to include the AU tunnel (where the flow exits), statistics above each panel. (v2: tunnel drawn, tighter layout.) Flow channels before and after stimulation in one model network, and their change (22 Dec 2026; DESCRIPTIVE, post hoc, no test).
M-B network 36 (best held-out fit). Steady injection at INJ2-4 (constant head) with the AU tunnel drained (dfnhm.backbone.steady_field,
the same solver as the L90 backbone metric). States: pre-stimulation, and after HS1 under Phase 3 rule A (1.5 m patch) and B
(seismic-area patch), and the extended-opening rules E1 (within 1 m of located events, 46 um) and E2 (along the zone, 5 m reach),
built exactly as in p3_model.py / rescore_ext_sim.py.
Top: share of the injected flow carried by each segment; bottom: change in segment flow, log10(|q_after| / |q_before|).
usage (from dfnhm/examples): python3 fig_flow_channels_v3.py   -> figures_out/paper/fig_flow_channels_v3.png/.pdf + out/flow_channels_v3.json"""
import os, sys, json, numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path[:0] = [HERE, os.path.join(HERE, "field_analysis")]
ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); STEM = os.path.join(ROOT, "figures_out", "paper", f"fig_flow_channels_{sys.argv[1]}_v1")
JS = os.path.join(HERE, "out", f"flow_channels_{sys.argv[1]}_v1.json")
assert not os.path.exists(STEM + ".png") and not os.path.exists(JS)
SEED, SRC = 36, None
_SRC = sys.argv[1]; sys.argv = ["p3_model.py", "mb", "steps"]
import p3_model as PMOD
SRC = _SRC
P3, PM = PMOD.P3, PMOD.PM
from dfnhm.backbone import steady_field
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize, TwoSlopeNorm, LinearSegmentedColormap
import isc_style as S

sd, nm, x = [m for m in P3.members(False) if int(m[0]) == SEED][0]; fw = PM.forward(sd); FAC = PMOD.FAC
u = fw.u; nb = ~np.asarray(u["bh"], bool); mid = np.asarray(u["mid"]); tree = cKDTree(mid)
def ev_inc(db):
    inc = np.zeros(len(mid))
    for h in P3.ORDER:
        P = PM.projected_events(fw, [h])[0]; msk = np.zeros(len(mid), bool)
        if len(P):
            for idx in tree.query_ball_point(P, 1.0): msk[idx] = True
        inc = np.maximum(inc, np.where(msk & nb, db, 0.0))
    return inc
def zone_inc():
    Z = fw.Z; r0, l0 = Z.R_NEAR, Z.LAM; inc = np.zeros(len(mid))
    try:
        Z.R_NEAR, Z.LAM = 1.5, 5.0
        for h in P3.ORDER: inc = np.maximum(inc, P3.DB * Z._v8_inc(fw.S, h, 1.0, "real"))
    finally: Z.R_NEAR, Z.LAM = r0, l0
    return np.where(nb, inc, 0.0)
MK = {v: P3.masks(fw, v) for v in ("A", "B")}
STATES = [("pre", np.zeros(len(mid))), ("A", P3.increment(fw, MK["A"], "HS1")), ("B", P3.increment(fw, MK["B"], "HS1")),
          ("E1", ev_inc(46e-6 * FAC)), ("E2", zone_inc())]
net = fw.m.net; X = np.asarray(net.nodes); seg = np.stack([X[net.seg_i], X[net.seg_j]], 1); ln = net.seg_len
bh = np.asarray(fw.S["bh"], bool)
Q, q = {}, {}
for k, inc in STATES:
    b = P3.props(fw, x, inc)[0]; F = steady_field(fw.m, b, mode="radial", well=SRC); Q[k] = float(F["Q"])
    qq = np.where(F["live"], np.abs(F["q"]), 0.0); qq[bh] = 0.0; q[k] = qq / max(Q[k], 1e-300)    # share of the injected flow

def top90(v):
    w = ln * v; o = np.argsort(-w); c = np.cumsum(w[o]) / w.sum(); return set(o[:np.searchsorted(c, 0.9) + 1])
B0 = top90(q["pre"]); stats = {}
for k, _ in STATES:
    Bk = top90(q[k]); stats[k] = dict(Q_ratio=Q[k] / Q["pre"], L90_m=float(ln[list(Bk)].sum()), J90=len(B0 & Bk) / len(B0 | Bk))

# ---- figure ----
LBL = SRC.upper()[:4] + "-" + SRC[-1]
S.apply(); W, H = 180, 134; fig = S.figure(W, H)
IV = {k: X[v] for k, v in net.wells.items()}; cx, cy = np.mean([p[0] for p in IV.values()]), np.mean([p[1] for p in IV.values()])
xl, yl = (21.0, 63.0), (22.0, 83.0)
cmapq = LinearSegmentedColormap.from_list("q", ["#d9d9d9", "#9ecae1", "#3182bd", "#08306b"]); nq = Normalize(-4, 0)
nd = TwoSlopeNorm(vcenter=0, vmin=-1.5, vmax=1.5); cmapd = LinearSegmentedColormap.from_list("d", [S.PRE, "#f2f2f2", S.POST])
LAB = {"pre": "Before stimulation", "A": "Rule A: 1.5 m patch", "B": "Rule B: seismic-area patch", "E1": "E1: near located events", "E2": "E2: along the zone, 5 m"}
w_ax, h_ax, x0, gap = 32.5, 47.0, 8.5, 1.8
def frame(ax):
    ax.set_xlim(xl); ax.set_ylim(yl); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(seg[bh], colors="#555555", lw=0.9, zorder=4))
    Sm = sys.modules[os.environ["SITESEC"]]
    for t in Sm.TUN: t = np.asarray(t) + Sm.SHIFT; ax.plot(t[:, 0], t[:, 1], color="#9a9a9a", lw=2.6, solid_capstyle="round", zorder=2)
    for k, p in IV.items(): ax.plot(*p, "o", ms=1.6, mfc="white", mec="#222222", mew=0.4, zorder=5)
    ax.plot(*IV[SRC], "*", ms=5.5, mfc="#ffd21a", mec="#222222", mew=0.4, zorder=6)
for i, (k, _) in enumerate(STATES):
    ax = S.axes(fig, x0 + i * (w_ax + gap), 76, w_ax, h_ax); frame(ax)
    lq = np.log10(np.maximum(q[k], 1e-12)); on = lq > -4; o = np.argsort(lq[on])
    ax.add_collection(LineCollection(seg[on][o], colors=cmapq(nq(lq[on][o])), lw=0.25 + 1.6 * nq(lq[on][o]), capstyle="round", zorder=3))
    ax.text(0.03, 0.97, LAB[k], transform=ax.transAxes, va="top", fontsize=6, color=S.INK, bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.6))
    if k != "pre":
        s = stats[k]; ax.text(1.0, 1.02, f"Q ×{s['Q_ratio']:.2f}   J90 {s['J90']:.2f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=5.6, color=S.INK2)
    S.letter(ax, "abcde"[i], dx_mm=-1.0, dy_mm=1.0)
    if i > 0:
        axd = S.axes(fig, x0 + i * (w_ax + gap), 22, w_ax, h_ax); frame(axd)
        live = (q[k] > 1e-4) | (q["pre"] > 1e-4); d = np.log10(np.maximum(q[k], 1e-8) / np.maximum(q["pre"], 1e-8))[live]; o = np.argsort(np.abs(d))
        axd.add_collection(LineCollection(seg[live][o], colors=cmapd(nd(d[o])), lw=0.3 + 1.2 * np.clip(np.abs(d[o]) / 1.5, 0, 1), capstyle="round", zorder=3))
        S.letter(axd, "fghi"[i - 1], dx_mm=-1.0)
axl = S.axes(fig, x0, 22, w_ax, h_ax); axl.axis("off")
axl.text(0, 1, f"Change in segment flow\n(after vs before), shown\nwhere either carries\n> 10⁻⁴ of the injected flow.\n\nStar: source {LBL}.\nCircles: packed intervals.\nGrey lines: boreholes.\n"
         "Thick grey: AU tunnel.\nQ: injected flow, after/before.\nJ90: overlap of the segments\ncarrying 90 % of the flow.", va="top", fontsize=5.6, color=S.INK2, transform=axl.transAxes)
cq = S.axes(fig, 40, 12.5, 45, 2.0); cb = fig.colorbar(plt.cm.ScalarMappable(nq, cmapq), cax=cq, orientation="horizontal")
cb.set_label("log₁₀ share of injected flow (a–e)", fontsize=6); cb.outline.set_edgecolor(S.SPC); cb.ax.tick_params(labelsize=5.6)
cd = S.axes(fig, 105, 12.5, 45, 2.0); cb2 = fig.colorbar(plt.cm.ScalarMappable(nd, cmapd), cax=cd, orientation="horizontal")
cb2.set_label("log₁₀ (flow after / flow before) (f–i)", fontsize=6); cb2.outline.set_edgecolor(S.SPC); cb2.ax.tick_params(labelsize=5.6)
fig.text(x0 / W, 129.0 / H, f"M-B network 36, steady injection at {LBL}, tunnel drained. Descriptive (post hoc); geometry fixed, openings prescribed.",
         fontsize=6, color=S.INK2, va="bottom")
S.save(fig, STEM)
os.makedirs(os.path.dirname(JS), exist_ok=True); json.dump(dict(seed=int(sd), source=SRC, stats=stats, Q=Q), open(JS, "x"), indent=1)
print(json.dumps(stats, indent=1))
