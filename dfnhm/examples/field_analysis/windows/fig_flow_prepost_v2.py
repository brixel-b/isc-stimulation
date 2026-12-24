"""Figure (24 Dec 2026; descriptive; Bernard 11:09): flow pathways before and after stimulation, G1 network 45 (step-E ensemble), step-A
state (160 m, closed edge, +3.0 / H 20 m / line), scenario K2 (46 um field-equivalent openings within 1 m of the located events of all six
stimulations, applied through Barton-Bandis, as scen_v3.py), field tests INJ1-1 and INJ2-4 at their pre and post rates.
Per segment: share of the injected water passing through it (volume over the test / injected volume), as fig_flow_stepA.
Columns: (a, d) before; (b, e) after K2, opened fractures outlined; (c, f) change log10(post/pre) on segments carrying >= 1e-3 in
either state. Bars: flow (flux x length) share per fracture population before / after.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_flow_prepost_v1.py -> figures_out/paper/fig_flow_prepost_v2.png/.pdf
v2: larger panels, shorter titles (v1 titles of b, e touched the panel letters); same data."""
import os, sys, json, subprocess, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
CACHE = os.path.join(EX, "out", "fig_flow_prepost_v1"); SEED = 45; SRCS = ["inj1p1", "inj2p4"]
if len(sys.argv) > 1:
    fn = os.path.join(CACHE, f"flow_r{SEED}.npz"); assert not os.path.exists(fn)
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json")))
    I = C.setup_env("v16u8", CAL, 160); M = C.Model(I, SEED); fw = M.fw; net = fw.m.net; Z = fw.Z; S = fw.S; G = S["sub"]; mech = fw.m.mech; u = fw.u
    from dfnhm.mechanics import barton_bandis, bb_invert
    from scipy.spatial import cKDTree
    nb = ~np.asarray(G["bh"], bool); inc_m = 46e-6 * 10.0 ** (float(CAL["M14_SHIFT"]) / 3); inc = np.zeros(len(G["sid"]))
    for h in Z.ORDER:
        E = Z.EV[h]
        if len(E): dd, _ = cKDTree(E).query(G["mid"]); inc = np.maximum(inc, np.where((dd <= Z.EV_DIST) & nb, inc_m, 0.0))
    def props(inc):
        b_new = np.where(nb, fw.b0 + inc, fw.b0); bz = bb_invert(b_new, G["sn"], mech); b, comp = barton_bandis(bz, G["sn"], mech)
        b = np.where(nb, b, fw.b0); st = np.where(nb, comp + b * fw.m.fluid.c_w, fw.st0); ls = net.seg_len; n = len(ls)
        return (np.bincount(G["sid"], G["l"] * b ** -3.0, n) / ls) ** (-1 / 3), np.bincount(G["sid"], G["l"] * st, n) / ls + S["s_m"]
    si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); ln = np.asarray(net.seg_len); n = len(si); bh = np.asarray(fw.S["bh"], bool)
    segel = np.full(n, -2)
    for e in sorted(set(fw.el)):
        w = np.bincount(u["sid"], u["l"] * (fw.el == e), n); segel = np.where(w > 0.5 * ln, e, segel)
    out = {}
    for st, iv, post in (("pre", np.zeros(len(G["sid"])), False), ("K2", inc, True)):
        bseg, sseg = props(iv); sol = fw.LT(fw.m, b=bseg, s=sseg); T = bseg ** 3 / (12 * fw.m.fluid.mu)
        for src in SRCS:
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
            _, rec = sol.run(t, q={net.wells[src]: Q}, record=list(sol.free)); P = np.zeros((len(t), len(net.nodes))); P[:, sol.free] = rec
            I_ = np.trapezoid(T[None, :] * np.abs(P[:, si] - P[:, sj]), t, axis=0)
            out[f"V_{st}_{src}"] = I_ / ln / (Q * t[-1]); out[f"FL_{st}_{src}"] = np.where(bh, 0.0, I_)
    opened_seg = np.bincount(G["sid"], G["l"] * (inc > 0), n) > 0.3 * ln
    os.makedirs(CACHE, exist_ok=True); X = np.asarray(net.nodes)
    np.savez(fn, seg=np.stack([X[si], X[sj]], 1), bh=bh, el=segel, opened=opened_seg, wx=np.array([X[v] for v in net.wells.values()]), wn=np.array(list(net.wells)), **out)
    sys.exit()
FNc = os.path.join(CACHE, f"flow_r{SEED}.npz")
if not os.path.exists(FNc):
    r = subprocess.run([sys.executable, os.path.join(WD, "fig_flow_prepost_v1.py"), "build"], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-3000:]
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_flow_prepost_v2"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, Normalize, LinearSegmentedColormap
import isc_style as ST
d = dict(np.load(FNc)); k0 = ~d["bh"]; wx = d["wx"]; wn = list(d["wn"]); c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5)
cmF = LinearSegmentedColormap.from_list("f", ["#dfe9f6", "#7fb0e0", "#2a6fdb", "#0b2e6b"]); nF = LogNorm(1e-3, 1.0)
cmD = LinearSegmentedColormap.from_list("d", ["#2166ac", "#92c5de", "#f2f2f2", "#f4a582", "#b2182b"]); nD = Normalize(-1.5, 1.5)
GRP = [("background", d["el"] == -1, "#b0b0b0"), ("damage S1", d["el"] == 6, "#e66101"), ("damage S3", d["el"] == 7, "#2e8b3a"), ("traces", (d["el"] >= 0) & (d["el"] <= 5), "#111111")]
LAB = dict(inj1p1="INJ1-1", inj2p4="INJ2-4")
ST.apply(); W, H = 180, 166; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; rows = [97.0, 27.0]
def base(ax):
    ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(d["seg"][k0], colors="#ececec", lw=0.25, zorder=1))
def flow(ax, v):
    k = k0 & (v >= nF.vmin); o = np.argsort(v[k]); seg, vv = d["seg"][k][o], v[k][o]
    ax.add_collection(LineCollection(seg, colors=cmF(nF(np.clip(vv, nF.vmin, nF.vmax))), lw=0.3 + 1.1 * (np.log10(np.clip(vv, 1e-3, 1)) + 3) / 3, capstyle="butt", zorder=2))
for r, src in enumerate(SRCS):
    y = rows[r]; ps = wx[wn.index(src)]; vp, vk = d[f"V_pre_{src}"], d[f"V_K2_{src}"]
    a = ST.axes(fig, x0s[0], y, s, s); base(a); flow(a, vp); a.set_title(f"{LAB[src]}: before", fontsize=6.6, pad=3)
    b = ST.axes(fig, x0s[1], y, s, s); base(b); flow(b, vk); b.add_collection(LineCollection(d["seg"][d["opened"] & k0], colors="#e6550d", lw=0.35, zorder=3, alpha=0.8))
    b.set_title(f"{LAB[src]}: after K2", fontsize=6.6, pad=3)
    c = ST.axes(fig, x0s[2], y, s, s); base(c); m = k0 & ((vp >= 1e-3) | (vk >= 1e-3)); dl = np.log10(np.maximum(vk, 1e-6) / np.maximum(vp, 1e-6))[m]
    o = np.argsort(np.abs(dl)); c.add_collection(LineCollection(d["seg"][m][o], colors=cmD(nD(np.clip(dl[o], -1.5, 1.5))), lw=0.35 + 0.6 * np.clip(np.abs(dl[o]), 0, 1.5) / 1.5, capstyle="butt", zorder=2))
    c.set_title(f"{LAB[src]}: change after / before", fontsize=6.6, pad=3)
    for ax_ in (a, b, c): ax_.plot(*ps, "*", ms=6, mfc="#e6550d", mec="#222222", mew=0.4, zorder=6)
    for ax_, L in zip((a, b, c), "abc" if r == 0 else "def"): ST.letter(ax_, L, dx_mm=-1.0, dy_mm=1.5)
    sh = lambda fl: [float(fl[g & k0].sum() / fl[k0].sum()) for _, g, _ in GRP]
    bp, bk = sh(d[f"FL_pre_{src}"]), sh(d[f"FL_K2_{src}"]); print(src, "before", np.round(bp, 3), "after", np.round(bk, 3),
          "segments >=1e-3 before/after", int((vp[k0] >= 1e-3).sum()), int((vk[k0] >= 1e-3).sum()), "median change", round(float(np.median(dl)), 3))
    ib = ST.axes(fig, x0s[2] + s + 4.0, y + 4.0, 12.0, s - 8.0) if False else None
    tx = "  ".join(f"{g[0]} {p:.0%}→{q:.0%}" for g, p, q in zip(GRP, bp, bk))
    fig.text(x0s[0] / W, (y - 3.2) / H, f"Flow share by population, before → after: {tx}", fontsize=5.6, color=ST.INK2, va="top")
c1 = ST.axes(fig, x0s[0] + 4, 12.5, 2 * s + gx - 8, 2.0); bar = fig.colorbar(plt.cm.ScalarMappable(nF, cmF), cax=c1, orientation="horizontal", extend="min")
bar.set_label("share of the injected water passing through the segment (a, b, d, e)", fontsize=5.8); bar.ax.tick_params(labelsize=5.6); bar.outline.set_edgecolor(ST.SPC)
c2 = ST.axes(fig, x0s[2] + 2, 12.5, s - 4, 2.0); bar2 = fig.colorbar(plt.cm.ScalarMappable(nD, cmD), cax=c2, orientation="horizontal", extend="both")
bar2.set_label("log10(after / before) (c, f)", fontsize=5.8); bar2.ax.tick_params(labelsize=5.6); bar2.outline.set_edgecolor(ST.SPC)
fig.text(x0s[0] / W, (H - 2.5) / H, f"G1 network {SEED}, step-A state (160 m, closed edge), scenario K2: 46 µm field-equivalent openings within 1 m of the located events of the six\n"
         "stimulations (Barton-Bandis), field tests at pre and post rates. Orange in (b, e): opened fractures. View 61 m × 61 m around the array; star: injection interval.", fontsize=5.8, color=ST.INK2, va="top")
ST.save(fig, STEM)
