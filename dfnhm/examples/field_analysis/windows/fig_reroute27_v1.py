"""fig_reroute27_v1 (29 Dec 2026, DESCRIPTIVE, display only; Bernard 09:14): flow rerouting, bridges and constrictions before and after
stimulation for the five cross-hole sources INJ1-1, INJ1-4, INJ2-4, INJ1-5, INJ2-5. G1 network 27 (best field-like network), states of
out/scen_gk9_v28: pre' (sealed fractures closed) and GK9o2m (bridges + re-matched gain-matched local opening, the primary state).
Per source (one row): steady injection at the source with the 160 m edge drained (dfnhm.backbone.steady_field), solved by the gated
dfnhm.steady.solve of xh_mean_v5 (t_connect 1e-14, maximum-principle tolerance 1e-8).
  columns 1-2: share of the injected flow per segment, before / after; column 3: log10(|q_after| / |q_before|) where either carries
  > 1e-4 of the injected flow.
  Bridges (yellow): segments reactivated by the K9o2 bridges (log aperture change > 0.3 against pre'); orange: gain-matched local opening.
  Constriction (X): binding constriction of invasion percolation from the source until the invaded cluster reaches 25 m (boreholes as
  conduits; as fig_prepost27_v4), before (open X) and after (filled X).
  Row text: Q = injected flow after/before; J90 = overlap of the segments carrying 90 % of the length-weighted flow; d_Q = channelling
  (p2m_metrics, as fig_prepost27); log T_b = binding constriction before -> after.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_reroute27_v1.py -> figures_out/paper/fig_reroute27_v1.png + out/reroute27_v1.json"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_reroute27_v1"); JS = os.path.join(EX, "out", "reroute27_v1.json")
assert not os.path.exists(STEM + ".png") and not os.path.exists(JS)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
cwd = os.getcwd(); import p2m_metrics as PM, perc4_radial_theory as P4; os.chdir(cwd)
from dfnhm.backbone import analyse
import dfnhm.backbone as _bb
from dfnhm import steady
from dfnhm.qc import gate, TOL_STEADY, TOL_BAL
QCREC = []
def _solve(net_, T, dn, dv, q=None):
    p, o = steady.solve(net_, T, dn, dv, q=q, t_connect=1e-14); r = steady.steady_qc(net_, T, p, dn, o, q=q, dir_vals=dv, t_connect=1e-14)
    v = np.asarray(dv, float); live = np.isfinite(p); exc = float(max(0.0, np.max(v.min() - p[live]), np.max(p[live] - v.max())) / (v.max() - v.min()))
    r.update(max_excursion=exc, ok=bool(r["rel_residual"] <= TOL_STEADY and r["dir_balance"] <= TOL_BAL and exc <= 1e-8)); QCREC.append(r); gate(r); return p, o
_bb.solve = _solve
SEED = 27; SRCS = ["inj1p1", "inj1p4", "inj2p4", "inj1p5", "inj2p5"]
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, SEED); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0); n = len(X)
edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{SEED}.npz")); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
bh = np.asarray(fw.S["bh"], bool); ln = np.asarray(net.seg_len); b0, b1 = Z["b_pre"], Z["b_GK9o2m"]
bridged = ((np.log10(Z["b_K9o2"]) - np.log10(b0)) > 0.3) & ~bh; opened = ((np.log10(b1) - np.log10(b0)) > 0.1) & ~bridged & ~bh
_, _, _, a_to, a_seg, ptr = PM._graph(net); lt = lambda b: np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
def top90(v):
    w = ln * v; o = np.argsort(-w); c = np.cumsum(w[o]) / w.sum(); return set(o[:np.searchsorted(c, 0.9) + 1])
RES, Q = {}, {}
for src in SRCS:
    s0 = int(net.wells[src]); dn = np.hypot(*(X - X[s0]).T); RES[src] = {}
    for k, b in (("pre", b0), ("post", b1)):
        A = analyse(fw.m, b, mode="radial", well=src); q = np.abs(A["field"]["q"]) / abs(A["Q"]); q[~A["field"]["live"]] = 0; q[bh] = 0
        Tl = np.where(bh, lt(b).max() + 5, lt(b)); Tq, rq, sq = P4.invasion_from(n, ptr, a_to, Tl[a_seg], a_seg, s0, dn); k25 = np.searchsorted(rq, 25, side="left") + 1; ib = int(np.argmin(Tq[:k25]))
        RES[src][k] = dict(q=q, Q=float(abs(A["Q"])), dQ=float(A["d_Q"]), Tb=float(Tq[ib]), sb=int(sq[ib]), rb=float(rq[ib]))
    B0, B1 = top90(RES[src]["pre"]["q"]), top90(RES[src]["post"]["q"])
    RES[src]["stats"] = dict(Q_ratio=RES[src]["post"]["Q"] / RES[src]["pre"]["Q"], J90=len(B0 & B1) / len(B0 | B1), dQ_pre=RES[src]["pre"]["dQ"], dQ_post=RES[src]["post"]["dQ"],
                             logTb_pre=RES[src]["pre"]["Tb"], logTb_post=RES[src]["post"]["Tb"], rb_pre=RES[src]["pre"]["rb"], rb_post=RES[src]["post"]["rb"])
    print(src, {k: round(v, 3) for k, v in RES[src]["stats"].items()}, flush=True)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import TwoSlopeNorm
import isc_style as ST
NM = dict(inj1p1="INJ1-1 (S1.2)", inj1p4="INJ1-4 (S3.1)", inj2p4="INJ2-4", inj1p5="INJ1-5 (S1.0)", inj2p5="INJ2-5")
SEG = np.stack([X[si], X[sj]], 1); C0 = np.array([82.0, 92.5]); HALF = 26.5
wells = [int(net.wells[w]) for w in net.wells if str(w).startswith(("inj", "prp"))]
ST.apply(); W = 180.0; s = 45.0; gx = 4.0; rowh = s + 9.0; top = 0.0; bot = 28.0; H = top + len(SRCS) * rowh + bot; fig = ST.figure(W, H)
x0 = [29.0 + j * (s + gx) for j in range(3)]
def frame(ax, src):
    ax.add_collection(LineCollection(SEG[~bh], colors="#e8e8e8", lw=0.25, zorder=1))
    for w in wells: ax.plot(*X[w], "o", ms=2.2, mfc="white", mec="#222222", mew=0.45, zorder=6)
    ax.plot(*X[int(net.wells[src])], "*", ms=7.5, mfc="#ffcc00", mec="#222222", mew=0.6, zorder=7)
    ax.set_xlim(C0[0] - HALF, C0[0] + HALF); ax.set_ylim(C0[1] - HALF, C0[1] + HALF); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
def overlays(ax, which):
    ax.add_collection(LineCollection(SEG[opened], colors="#f28e2b", lw=1.0, alpha=0.8, zorder=4))
    ax.add_collection(LineCollection(SEG[bridged], colors="#111111", lw=2.4, capstyle="round", zorder=5)); ax.add_collection(LineCollection(SEG[bridged], colors="#f0c419", lw=1.2, capstyle="round", zorder=5.1))
def cross(ax, src, k, filled):
    e = RES[src][k]["sb"]; m = SEG[e].mean(0)
    ax.plot(*m, "X", ms=6.5, mfc="#d62728" if filled else "white", mec="#222222", mew=0.7, zorder=8)
lcs = None
for r, src in enumerate(SRCS):
    y = H - top - (r + 1) * rowh + 2.0; st = RES[src]["stats"]
    for j, k in enumerate(("pre", "post")):
        ax = ST.axes(fig, x0[j], y, s, s); frame(ax, src); v = RES[src][k]["q"]; o = np.argsort(v); o = o[v[o] > 1e-4]; c = np.clip(v[o], 1e-4, 1)
        lc = LineCollection(SEG[o], array=np.log10(c), cmap="Blues", norm=plt.Normalize(-4, 0), linewidths=0.3 + 1.5 * (np.log10(c) + 4) / 4, zorder=3); ax.add_collection(lc); lcs = lc
        if k == "post": overlays(ax, k)
        cross(ax, src, k, filled=(k == "post"))
        if r == 0: ax.set_title("before (pre')" if k == "pre" else "after (GK9o2m)", fontsize=6.6, pad=3)
    bx = ST.axes(fig, x0[2], y, s, s); frame(bx, src)
    q0, q1 = RES[src]["pre"]["q"], RES[src]["post"]["q"]; d = np.log10(np.clip(q1, 1e-9, None)) - np.log10(np.clip(q0, 1e-9, None)); sel = np.maximum(q0, q1) > 1e-4; o = np.where(sel)[0]; o = o[np.argsort(np.abs(d[o]))]
    lcd = LineCollection(SEG[o], array=d[o], cmap="RdBu_r", norm=TwoSlopeNorm(0, -1.5, 1.5), linewidths=0.4 + 1.2 * np.clip(np.abs(d[o]) / 1.5, 0, 1), zorder=3); bx.add_collection(lcd)
    overlays(bx, "post"); cross(bx, src, "pre", False); cross(bx, src, "post", True)
    if r == 0: bx.set_title("change, after vs before", fontsize=6.6, pad=3)
    fig.text(3.0 / W, (y + s - 1.0) / H, f"{'abcde'[r]}.  {NM[src]}", fontsize=6.8, fontweight="bold", va="top", color=ST.INK)
    fig.text(3.0 / W, (y + s - 6.5) / H, f"Q ×{st['Q_ratio']:.2f}\nJ90 {st['J90']:.2f}\nd$_Q$ {st['dQ_pre']:.3f}\n  → {st['dQ_post']:.3f}\nlog T$_b$ {st['logTb_pre']:.2f}\n  → {st['logTb_post']:.2f}",
             fontsize=5.6, va="top", color=ST.INK2, linespacing=1.3)
cb = fig.colorbar(lcs, cax=ST.axes(fig, x0[0] + 4, 19.5, 2 * s - 4, 2.0), orientation="horizontal"); cb.set_label("log$_{10}$ share of injected flow (columns 1-2)", fontsize=5.6); cb.ax.tick_params(labelsize=5.2); cb.outline.set_edgecolor(ST.SPC)
cb2 = fig.colorbar(lcd, cax=ST.axes(fig, x0[2] + 2, 19.5, s - 4, 2.0), orientation="horizontal"); cb2.set_label("log$_{10}$ (q after / q before)", fontsize=5.6); cb2.ax.tick_params(labelsize=5.2); cb2.outline.set_edgecolor(ST.SPC)
fig.text(3.0 / W, 4.0 / H, "G1 network 27; steady injection at the source (star), 160 m edge drained; circles: packed intervals. Yellow: bridges (K9o2); orange: gain-matched local opening.\n"
         "X: binding constriction of invasion to 25 m (open: before; red: after). Q: injected flow after/before; J90: overlap of the 90 % flow segments; d$_Q$: channelling. Display only.",
         fontsize=5.4, color=ST.INK2, va="center")
ST.save(fig, STEM)
json.dump(dict(seed=SEED, state_after="GK9o2m", sources=SRCS, stats={s_: RES[s_]["stats"] for s_ in SRCS}, qc=dict(n=len(QCREC), all_ok=all(r["ok"] for r in QCREC),
               max_excursion=max(r["max_excursion"] for r in QCREC))), open(JS, "x"), indent=1)
