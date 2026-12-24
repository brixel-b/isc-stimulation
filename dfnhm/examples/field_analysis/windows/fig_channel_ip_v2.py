"""Figure (24 Dec 2026, descriptive; Bernard 13:17): channelling and invasion percolation before and after, G1 network 27, source INJ1-1.
States pre, K2 (event-located opening), K5 (inter-borehole linking); segment apertures from out/conn_states_v7 (K2) and out/scen_discrim_v6
(pre, K5). Row 1: steady flow from INJ1-1 to the 160 m edge (as conn_v1 / p2m M2): |q|/Q per segment; title: d_Q and L90 (all sources'
medians are in out/conn_v1). Row 2: invasion percolation from INJ1-1 (p2m M5 / perc4, boreholes conduits) until the invaded cluster reaches
25 m: invaded segments coloured by invasion step; cross: binding constriction (lowest log T invaded before 25 m); dashed circle: 10 m.
v2: colour-bar labels aligned at the same height (v1: offset by the tick-label heights); same data.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_channel_ip_v2.py -> figures_out/paper/fig_channel_ip_v2.png/.pdf"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_channel_ip_v2"); assert not os.path.exists(STEM + ".png")
SEED, SRC = 27, "inj1p1"; os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json")))
I = C.setup_env("v16u8", CAL, 160); M = C.Model(I, SEED); fw = M.fw; net = fw.m.net
cwd = os.getcwd(); import p2m_metrics as PM, perc4_radial_theory as P4; os.chdir(cwd)
from dfnhm.backbone import analyse
X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
type(net).outer_nodes = property(lambda self: edge)
Z6 = np.load(os.path.join(EX, "out", "scen_discrim_v6", "v16u8", f"seg_{SEED}.npz")); Z7 = np.load(os.path.join(EX, "out", "conn_states_v7", "v16u8", f"seg_{SEED}.npz"))
ST_ = [("pre", "Before", Z6["b_pre"]), ("K2", "After K2 (event-located)", Z7["b_K2"]), ("K5", "After K5 (inter-borehole linking)", Z6["b_K5"])]
si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); ln = np.asarray(net.seg_len); bh = np.asarray(fw.S["bh"], bool); n = len(X)
_, _, _, a_to, a_seg, ptr = PM._graph(net); s0 = int(net.wells[SRC]); dn = np.hypot(*(X - X[s0]).T); SEG = np.stack([X[si], X[sj]], 1)
CM = json.load(open(os.path.join(EX, "out", "conn_v1", f"r{SEED}.json")))
R = {}
for k, _, b in ST_:
    A = analyse(fw.m, b, mode="radial", well=SRC); q = np.abs(A["field"]["q"]) / abs(A["Q"]); live = A["field"]["live"]; q[~live] = 0
    w = ln * q; oo = np.argsort(-w[live]); cum = np.cumsum(w[live][oo]) / w[live].sum(); L90 = ln[live][oo][:np.searchsorted(cum, 0.9) + 1].sum() / ln[live].sum()
    Tl = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)); Tl = np.where(bh, Tl.max() + 5, Tl)
    Tq, rq, sq = P4.invasion_from(n, ptr, a_to, Tl[a_seg], a_seg, s0, dn); k25 = np.searchsorted(rq, 25, side="left") + 1; ib = int(np.argmin(Tq[:k25]))
    R[k] = dict(q=q, dQ=float(A["d_Q"]), L90=float(L90), sq=sq[:k25], Tb=float(Tq[ib]), sb=int(sq[ib]), rb=float(rq[ib]))
    print(k, "dQ %.3f L90 %.3f | IP: n inv %d, logT_b %.2f at r %.1f m" % (R[k]["dQ"], R[k]["L90"], k25, R[k]["Tb"], R[k]["rb"]), "| conn_v1 M5", round(CM["states"][k]["M5"][SRC]["logT_b"], 2))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, Normalize, LinearSegmentedColormap
import isc_style as ST
c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5); k0 = ~bh
cmF = LinearSegmentedColormap.from_list("f", ["#dfe9f6", "#7fb0e0", "#2a6fdb", "#0b2e6b"]); nF = LogNorm(1e-3, 1.0)
cmI = LinearSegmentedColormap.from_list("i", ["#4a1486", "#807dba", "#bcbddc"]); 
ST.apply(); W, H = 180, 150; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; rows = [83.0, 19.0]
def base(ax):
    ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(SEG[k0], colors="#ececec", lw=0.25, zorder=1))
    ax.add_collection(LineCollection(SEG[bh], colors="#555555", lw=0.5, zorder=2))
for j, (k, lab, b) in enumerate(ST_):
    r = R[k]; a = ST.axes(fig, x0s[j], rows[0], s, s); base(a); v = r["q"]; m = k0 & (v >= nF.vmin); o = np.argsort(v[m])
    a.add_collection(LineCollection(SEG[m][o], colors=cmF(nF(np.clip(v[m][o], 1e-3, 1))), lw=0.3 + 1.1 * (np.log10(np.clip(v[m][o], 1e-3, 1)) + 3) / 3, capstyle="butt", zorder=3))
    a.set_title(f"{lab}\nchannelling d$_Q$ {r['dQ']:.3f}, L90 {r['L90']:.3f}", fontsize=6.4, pad=3)
    c = ST.axes(fig, x0s[j], rows[1], s, s); base(c); sq = r["sq"]; sq = sq[~bh[sq]]; order = np.linspace(0, 1, len(sq))
    c.add_collection(LineCollection(SEG[sq], colors=cmI(order), lw=0.9, capstyle="butt", zorder=3))
    c.plot(*SEG[r["sb"]].mean(0), "X", ms=6, mfc="#d7301f", mec="#222222", mew=0.4, zorder=6)
    th = np.linspace(0, 2 * np.pi, 200); c.plot(X[s0, 0] + 10 * np.cos(th), X[s0, 1] + 10 * np.sin(th), ls=(0, (2, 2)), lw=0.6, c="#777777", zorder=4)
    c.set_title(f"invasion to 25 m: binding constriction\nlog T$_b$ {r['Tb']:.2f} at {r['rb']:.0f} m", fontsize=6.4, pad=3)
    for ax_ in (a, c): ax_.plot(*X[s0], "*", ms=6.5, mfc="#e6550d", mec="#222222", mew=0.4, zorder=7)
    ST.letter(a, "abc"[j], dx_mm=-1.0, dy_mm=1.5); ST.letter(c, "def"[j], dx_mm=-1.0, dy_mm=1.5)
c1 = ST.axes(fig, x0s[0] + 4, 10.0, s + gx + s / 2 - 8, 2.0); bar = fig.colorbar(plt.cm.ScalarMappable(nF, cmF), cax=c1, orientation="horizontal", extend="min")
fig.text((x0s[0] + 4 + (s + gx + s / 2 - 8) / 2) / W, 2.0 / H, "steady flow share |q| / Q (a-c)", fontsize=5.8, ha="center", va="bottom"); bar.ax.tick_params(labelsize=5.6); bar.outline.set_edgecolor(ST.SPC)
c2 = ST.axes(fig, x0s[1] + s / 2 + 8, 10.0, s + gx + s / 2 - 12, 2.0); bar2 = fig.colorbar(plt.cm.ScalarMappable(Normalize(0, 1), cmI), cax=c2, orientation="horizontal")
fig.text((x0s[1] + s / 2 + 8 + (s + gx + s / 2 - 12) / 2) / W, 2.0 / H, "invasion step, first → last (d-f)", fontsize=5.8, ha="center", va="bottom"); bar2.set_ticks([0, 1]); bar2.set_ticklabels(["first", "last"]); bar2.ax.tick_params(labelsize=5.6); bar2.outline.set_edgecolor(ST.SPC)
fig.text(x0s[0] / W, (H - 2.5) / H, f"G1 network {SEED}, step-A state, source INJ1-1 (star). Steady flow to the 160 m edge (diagnostic boundary). Invasion percolation: boreholes (dark grey)\n"
         "are conduits; cross = lowest log T invaded before the cluster reaches 25 m; dashed circle 10 m. View 61 m × 61 m around the array.", fontsize=5.8, color=ST.INK2, va="top")
ST.save(fig, STEM)
