"""v7 (29 Dec 2026): v6 on the post-audit states (out/scen_gk9_v28: pre', G2, K9o2, GK9o2m) with the gated steady solver of xh_mean_v5 (t_connect 1e-14, maximum-principle tolerance 1e-8); same layout.
v6: letters on the title line (v5: bottom-row letters sat on the top-row frames), less empty space at the top; same data.
v5: panel letters placed just above each panel (dx -2 mm); v4 failed the layout check (letter a off the figure).
v4: panels shifted right (letter a left of the figure in v3); JSON written only after a successful save; same data.
v3: taller figure, colour bars raised (v2: colour-bar labels and letter a outside the figure; JSON only); same data.
v2: rows further apart (bottom panel letters overlapped the Q/J90 boxes in v1, which saved only its JSON); same data.
Flow channels before and after stimulation in the current model (25 Dec 2026; DESCRIPTIVE, display only; Bernard 16:41 'go with 1').
Update of fig_flow_channels_v3 (M-B network 36, Phase 3 rules A/B/E1/E2, now superseded). G1 network 27 (out/scen_gk9_v28): states pre',
G (local gain-matched opening at the six stimulated intervals), K9o (best-placed <= 5 m bridge per stimulation) and GK9o (both).
Steady injection at INJ2-4 with the 160 m edge drained (dfnhm.backbone.steady_field, as fig_diversion27_v7).
Top: share of the injected flow per segment; bottom: log10(|q_after| / |q_before|) where either carries > 1e-4 of the injected flow.
Q = injected flow after/before; J90 = overlap (Jaccard) of the segments carrying 90 % of the length-weighted flow, after vs before.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_flow_channels27_v7.py -> figures_out/paper/fig_flow_channels27_v7.png + out/flow_channels27_v7.json"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_flow_channels27_v7"); JS = os.path.join(EX, "out", "flow_channels27_v7.json")
assert not os.path.exists(STEM + ".png") and not os.path.exists(JS)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.backbone import steady_field
import dfnhm.backbone as _bb
from dfnhm import steady
from dfnhm.qc import gate, TOL_STEADY, TOL_BAL
QCREC = []
def _solve(net_, T, dn, dv, q=None):
    p, o = steady.solve(net_, T, dn, dv, q=q, t_connect=1e-14); r = steady.steady_qc(net_, T, p, dn, o, q=q, dir_vals=dv, t_connect=1e-14)
    v = np.asarray(dv, float); live = np.isfinite(p); exc = float(max(0.0, np.max(v.min() - p[live]), np.max(p[live] - v.max())) / (v.max() - v.min()))
    r.update(max_excursion=exc, ok=bool(r['rel_residual'] <= TOL_STEADY and r['dir_balance'] <= TOL_BAL and exc <= 1e-8)); QCREC.append(r); gate(r); return p, o
_bb.solve = _solve
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, 27); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0)
edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", "seg_27.npz")); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
bh = np.asarray(fw.S["bh"], bool); ln = np.asarray(net.seg_len); SRC = "inj2p4"; STATES = ["pre", "G2", "K9o2", "GK9o2m"]
q, Q = {}, {}
for k in STATES:
    f = steady_field(fw.m, Z[f"b_{k}"], "radial", SRC); v = np.abs(f["q"]) / abs(f["Q"]); v[~f["live"]] = 0; v[bh] = 0; q[k] = v; Q[k] = float(abs(f["Q"]))
def top90(v):
    w = ln * v; o = np.argsort(-w); c = np.cumsum(w[o]) / w.sum(); return set(o[:np.searchsorted(c, 0.9) + 1])
B0 = top90(q["pre"]); stats = {k: dict(Q_ratio=Q[k] / Q["pre"], J90=len(B0 & top90(q[k])) / len(B0 | top90(q[k])), L90_m=float(ln[list(top90(q[k]))].sum())) for k in STATES}
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm
import isc_style as ST
SEG = np.stack([X[si], X[sj]], 1); C0 = np.array([82.0, 92.5]); HALF = 26.5; a = int(net.wells[SRC])
wells = [int(net.wells[w]) for w in net.wells if not str(w).startswith("au")] if isinstance(net.wells, dict) else []
ST.apply(); W, H = 184, 122; fig = ST.figure(W, H); s = 40.0; gx = 3.5; x0 = [9.0 + i * (s + gx) for i in range(4)]; rows = [70.0, 22.0]
TT = {"pre": "Before stimulation", "G2": "G2: local openings", "K9o2": "K9o2: bridges", "GK9o2m": "GK9o2m: both"}
def frame(ax):
    ax.add_collection(LineCollection(SEG[~bh], colors="#e6e6e6", lw=0.25, zorder=1))
    for w in wells: ax.plot(*X[w], "o", ms=2.4, mfc="white", mec="#222222", mew=0.5, zorder=6)
    ax.plot(*X[a], "*", ms=8, mfc="#ffcc00", mec="#222222", mew=0.6, zorder=7)
    ax.set_xlim(C0[0] - HALF, C0[0] + HALF); ax.set_ylim(C0[1] - HALF, C0[1] + HALF); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
for j, k in enumerate(STATES):
    ax = ST.axes(fig, x0[j], rows[0], s, s); frame(ax); v = q[k]; o = np.argsort(v); o = o[v[o] > 1e-4]; c = np.clip(v[o], 1e-4, 1)
    lc = LineCollection(SEG[o], array=np.log10(c), cmap="Blues", norm=plt.Normalize(-4, 0), linewidths=0.3 + 1.6 * (np.log10(c) + 4) / 4, zorder=3); ax.add_collection(lc)
    ax.set_title(TT[k], fontsize=6.4, pad=3, loc="right")
    if k != "pre": ax.text(0.97, 0.03, f"Q ×{stats[k]['Q_ratio']:.2f}\nJ90 {stats[k]['J90']:.2f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=5.4, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.4), zorder=8)
    ST.letter(ax, "abcd"[j], dx_mm=-1, dy_mm=0.8)
    if k == "pre": lc0 = lc
    else:
        bx = ST.axes(fig, x0[j], rows[1], s, s); frame(bx); d = np.log10(np.clip(q[k], 1e-9, None)) - np.log10(np.clip(q["pre"], 1e-9, None)); sel = np.maximum(q[k], q["pre"]) > 1e-4; o = np.where(sel)[0]; o = o[np.argsort(np.abs(d[o]))]
        lcd = LineCollection(SEG[o], array=d[o], cmap="RdBu_r", norm=TwoSlopeNorm(0, -1.5, 1.5), linewidths=0.4 + 1.2 * np.clip(np.abs(d[o]) / 1.5, 0, 1), zorder=3); bx.add_collection(lcd)
        bx.set_title(f"change, {k} vs before", fontsize=6.4, pad=3, loc="right"); ST.letter(bx, "efg"[j - 1], dx_mm=-1, dy_mm=0.8)
fig.text(x0[0] / W, (rows[1] + s - 2) / H, "Change in segment flow\n(after vs before), where\neither carries > 10$^{-4}$\nof the injected flow.\n\nStar: source INJ2-4.\nCircles: packed intervals.\nQ: injected flow, after/before.\nJ90: overlap of the segments\ncarrying 90 % of the flow.",
         va="top", fontsize=5.4, color=ST.INK2)
cb = fig.colorbar(lc0, cax=ST.axes(fig, 30, 12.0, 50, 2.0), orientation="horizontal"); cb.set_label("log$_{10}$ share of injected flow (a–d)", fontsize=5.6); cb.ax.tick_params(labelsize=5.2); cb.outline.set_edgecolor(ST.SPC)
cb2 = fig.colorbar(lcd, cax=ST.axes(fig, 105, 12.0, 50, 2.0), orientation="horizontal"); cb2.set_label("log$_{10}$ (flow after / flow before) (e–g)", fontsize=5.6); cb2.ax.tick_params(labelsize=5.2); cb2.outline.set_edgecolor(ST.SPC)
fig.text(x0[0] / W, (H - 2.0) / H, "G1 network 27, steady injection at INJ2-4, 160 m edge drained. Descriptive (display only); geometry fixed, post-audit states (out/scen_gk9_v28).", fontsize=5.6, color=ST.INK2, va="top")
print(json.dumps(stats)); ST.save(fig, STEM); json.dump(dict(seed=27, source=SRC, stats=stats, Q=Q, qc=QCREC), open(JS, "x"), indent=1)
