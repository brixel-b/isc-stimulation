"""Figure (24 Dec 2026; descriptive): share of the injected water passing through each segment of the G1 network of fig_dfn_stepA_v1
(seed 29, step-A conditioned state: 160 m, closed edge, +3.0 / H 20 m / line source, no element multipliers), for the three field tests
INJ1-1, INJ1-4, INJ2-4 (pre-stimulation rates and durations as in step 2).
Per segment: volume through it over the test, V = integral of T |p_i - p_j| / l dt (T = b^3/(12 mu), per unit height), divided by the
injected volume Q x duration (per unit height). Values can exceed 1 summed along a path; a segment carrying all the injected water has 1.
Inset bars: share of flow-length (integral of T |dp| dt, as in the v16 pre-check) per fracture population.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_flow_stepA_v1.py -> figures_out/paper/fig_flow_stepA_v4.png/.pdf
v4 (Bernard 01:17): square 61 m x 61 m views centred at (82, 92.5) m, the centre of the earlier DFN figures.
v3 (Bernard 00:59): boreholes and packed intervals removed; only the injection interval (star) is shown.
v2: bars moved below the maps (in v1 they covered borehole lines); colour bar vertical; same data (cache out/fig_flow_stepA_v1)."""
import os, sys, json, subprocess, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
CACHE = os.path.join(EX, "out", "fig_flow_stepA_v1"); SEED = 29; CAL = dict(M14_SHIFT=3.0, H=20.0, LINE=1); L = 160; SRCS = ["inj1p1", "inj1p4", "inj2p4"]
if len(sys.argv) > 1:
    fn = os.path.join(CACHE, f"flow_r{SEED}.npz"); assert not os.path.exists(fn)
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", CAL, L); M = C.Model(I, SEED); fw = M.fw; net = fw.m.net; u = fw.u
    b, s = fw.properties(np.zeros(9), np.zeros(9), 0.0); sol = fw.LT(fw.m, b=b, s=s)
    X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(si); ln = np.asarray(net.seg_len); segel = np.full(n, -2)
    for e in sorted(set(fw.el)):
        w = np.bincount(u["sid"], u["l"] * (fw.el == e), n); segel = np.where(w > 0.5 * ln, e, segel)
    T = b ** 3 / (12 * fw.m.fluid.mu); bh = np.asarray(fw.S["bh"], bool); out = {}
    for src in SRCS:
        q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
        _, rec = sol.run(t, q={net.wells[src]: Q}, record=list(sol.free)); P = np.zeros((len(t), len(net.nodes))); P[:, sol.free] = rec
        dP = np.abs(P[:, si] - P[:, sj]); out[f"V_{src}"] = np.trapezoid(T[None, :] * dP, t, axis=0) / ln / (Q * t[-1])
        out[f"FL_{src}"] = np.where(bh, 0.0, np.trapezoid(T[None, :] * dP, t, axis=0))
    os.makedirs(CACHE, exist_ok=True)
    np.savez(fn, seg=np.stack([X[si], X[sj]], 1), bh=bh, el=segel, ln=ln, wx=np.array([X[v] for v in net.wells.values()]),
             wn=np.array(list(net.wells)), **out)
    sys.exit()
FNc = os.path.join(CACHE, f"flow_r{SEED}.npz")
if not os.path.exists(FNc):
    r = subprocess.run([sys.executable, os.path.join(WD, "fig_flow_stepA_v1.py"), "build"], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-3000:]
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_flow_stepA_v4"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, LinearSegmentedColormap
import isc_style as ST
d = dict(np.load(FNc, allow_pickle=False)); k0 = ~d["bh"]; wx = d["wx"]; wn = list(d["wn"]); c0 = wx.mean(0)
c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5)
GRP = [("background", d["el"] == -1, "#b0b0b0"), ("damage S1", d["el"] == 6, "#e66101"), ("damage S3", d["el"] == 7, "#2e8b3a"),
       ("traces", (d["el"] >= 0) & (d["el"] <= 5), "#111111")]
cm = LinearSegmentedColormap.from_list("f", ["#dfe9f6", "#7fb0e0", "#2a6fdb", "#0b2e6b"]); nrm = LogNorm(1e-3, 1.0)
LAB = dict(inj1p1="INJ1-1", inj1p4="INJ1-4", inj2p4="INJ2-4")
ST.apply(); W, H = 180, 108; fig = ST.figure(W, H); hz = 47.0; wz = 47.0; gap = 5.0; y0 = 44.0
for i, src in enumerate(SRCS):
    x0 = 4 + i * (wz + gap); ax = ST.axes(fig, x0, y0, wz, hz); ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    v = d[f"V_{src}"]; ax.add_collection(LineCollection(d["seg"][k0], colors="#e6e6e6", lw=0.25, zorder=1))
    k = k0 & (v >= nrm.vmin); o = np.argsort(v[k]); seg, vv = d["seg"][k][o], v[k][o]
    ax.add_collection(LineCollection(seg, colors=cm(nrm(np.clip(vv, nrm.vmin, nrm.vmax))), lw=0.3 + 1.1 * (np.log10(np.clip(vv, 1e-3, 1)) + 3) / 3, capstyle="butt", zorder=2))
    ps = wx[wn.index(src)]; ax.plot(*ps, "*", ms=6, mfc="#e6550d", mec="#222222", mew=0.4, zorder=6)
    ax.set_title(f"Injection at {LAB[src]}", fontsize=6.8, pad=3, loc="center")
    fl = d[f"FL_{src}"]; sh = [float(fl[g & k0].sum() / fl[k0].sum()) for _, g, _ in GRP]
    ib = ST.axes(fig, x0 + 15.0, 14.0, wz - 17.0, 17.0); ib.barh(range(4), sh, color=[g[2] for g in GRP], height=0.62)
    ib.set_yticks(range(4)); ib.set_yticklabels([g[0] for g in GRP], fontsize=5.2); ib.invert_yaxis(); ib.set_xlim(0, 1); ib.set_xticks([0, 0.5, 1])
    ib.tick_params(axis="x", labelsize=5.0, length=1.5, pad=1); ib.tick_params(axis="y", length=0, pad=1.5); ib.set_xlabel("share of flow", fontsize=5.2, labelpad=1)
    for sp in ("top", "right"): ib.spines[sp].set_visible(False)
    for j, x in enumerate(sh): ib.text(min(x + 0.03, 0.80), j, f"{x:.0%}", va="center", fontsize=5.0, color=ST.INK2)
    ST.letter(ax, "abc"[i], dx_mm=-1.0, dy_mm=1.5)
    print(src, {g[0]: round(x, 3) for g, x in zip(GRP, sh)}, "segments carrying >= 10 %:", int((v[k0] >= 0.1).sum()))
cb = ST.axes(fig, 4 + 3 * wz + 2 * gap + 5.0, y0, 2.2, hz)
bar = fig.colorbar(plt.cm.ScalarMappable(nrm, cm), cax=cb, orientation="vertical", extend="min")
bar.set_label("share of the injected water\npassing through the segment", fontsize=6.0); bar.ax.tick_params(labelsize=5.8); bar.outline.set_edgecolor(ST.SPC)
fig.text(4 / W, (H - 2.5) / H, f"G1 network of fig_dfn_stepA_v1 (seed {SEED}, step-A conditioned state, 160 m, closed edge), pre-stimulation field tests. 61 m × 61 m\n"
         "around the borehole array; star: injection interval. Bars: share of the flow (time-integrated flux × length) per fracture population.", fontsize=6.0, color=ST.INK2, va="top")
ST.save(fig, STEM)
