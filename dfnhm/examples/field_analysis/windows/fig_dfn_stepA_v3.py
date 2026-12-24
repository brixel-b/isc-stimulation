"""Figure (24 Dec 2026; descriptive): one G1 network (v16u8, seed 29, passes the topology screen) at the conditioned state of framework v2
step A: 160 m domain, closed edge, global scaling +3.0 / H 20 m / line source (first stage on the screened seeds 4, 7, 9, 12, 13, 17, 19,
20, server summary 24 Dec 00:35), element multipliers 0, interval T from the pre-stimulation pulse tests x 10^shift.
(a) whole domain, fractures by population; (b) borehole array, log T per segment; (c) borehole array, fractures by population.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_dfn_stepA_v1.py -> figures_out/paper/fig_dfn_stepA_v3.png/.pdf
v3: all three panels the same size (v2: panel a taller).
v2 (Bernard 01:17): square 61 m x 61 m views centred on the centre of the earlier DFN figures, (42, 52.5) m in the 80 m domain =
(82, 92.5) m here (the 160 m grid is the 80 m grid shifted by 40 m); same cached network."""
import os, sys, json, subprocess, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
CACHE = os.path.join(EX, "out", "fig_dfn_stepA_v1"); SEED = 29; CAL = dict(M14_SHIFT=3.0, H=20.0, LINE=1); L = 160
if len(sys.argv) > 1:
    fn = os.path.join(CACHE, f"v16u8_L160_noflow_r{SEED}.npz"); assert not os.path.exists(fn)
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", CAL, L); M = C.Model(I, SEED); fw = M.fw; net = fw.m.net; u = fw.u
    b, _ = fw.properties(np.zeros(9), np.zeros(9), 0.0)
    X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(si); ln = np.asarray(net.seg_len); segel = np.full(n, -2)
    for e in sorted(set(fw.el)):
        w = np.bincount(u["sid"], u["l"] * (fw.el == e), n); segel = np.where(w > 0.5 * ln, e, segel)
    os.makedirs(CACHE, exist_ok=True)
    np.savez(fn, seg=np.stack([X[si], X[sj]], 1), lT=np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)), bh=np.asarray(fw.S["bh"], bool),
             el=segel, ln=ln, fid=np.asarray(net.seg_fid), wx=np.array([X[v] for v in net.wells.values()]), nfix=len(fw.S["drained"]) if fw.S["drained"] is not None else -1)
    sys.exit()
FNc = os.path.join(CACHE, f"v16u8_L160_noflow_r{SEED}.npz")
if not os.path.exists(FNc):
    r = subprocess.run([sys.executable, os.path.join(WD, "fig_dfn_stepA_v1.py"), "build"], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-3000:]
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_dfn_stepA_v3"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize, LinearSegmentedColormap
from matplotlib.patches import Rectangle
import isc_style as ST
d = dict(np.load(FNc)); k0 = ~d["bh"]
wx = d["wx"]; c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5)
GRP = [("background", lambda e: e == -1, "#b0b0b0", 0.3), ("damage zone S1", lambda e: e == 6, "#e66101", 0.55),
       ("damage zone S3", lambda e: e == 7, "#2e8b3a", 0.55), ("fault-core traces", lambda e: (e >= 0) & (e <= 5), "#111111", 0.9)]
cm = LinearSegmentedColormap.from_list("t", ["#fee6ce", "#fdae6b", "#e6550d", "#7f2704"]); nrm = Normalize(-9, -3.5)
ST.apply(); W, H = 180, 100; fig = ST.figure(W, H)
ha = 52.0; ya = 31.0; hz = 52.0; wz = 52.0
xa = 12.0; xb = xa + ha + 7.0; xc = xb + wz + 4.0
def pops(ax, lwf=1.0):
    for nm, f, col, lw in GRP:
        k = f(d["el"]) & k0
        ax.add_collection(LineCollection(d["seg"][k], colors=col, lw=lw * lwf, capstyle="butt", zorder=3 if nm == "fault-core traces" else 2))
def wells(ax, ms):
    ax.add_collection(LineCollection(d["seg"][d["bh"]], colors="#444444", lw=0.6, zorder=4))
    for p in wx: ax.plot(*p, "o", ms=ms, mfc="white", mec="#222222", mew=0.35, zorder=5)
a = ST.axes(fig, xa, ya, ha, ha); a.set_xlim(0, L); a.set_ylim(0, L); a.set_aspect("equal"); a.set_xticks([0, 40, 80, 120, 160]); a.set_yticks([0, 40, 80, 120, 160])
a.set_xlabel("x in section (m)"); a.set_ylabel("y in section (m)"); pops(a, 0.8); wells(a, 0.8)
a.add_patch(Rectangle((XL[0], YL[0]), 61, 61, fill=False, ec="#2a6fdb", lw=0.7, zorder=6))
a.set_title("(a) whole 160 m domain, closed edge", fontsize=6.6, pad=3, loc="left")
b = ST.axes(fig, xb, ya, wz, hz); b.set_xlim(XL); b.set_ylim(YL); b.set_aspect("equal"); b.set_xticks([]); b.set_yticks([])
o = np.argsort(d["lT"][k0]); seg, lt = d["seg"][k0][o], d["lT"][k0][o]
b.add_collection(LineCollection(seg, colors=cm(nrm(lt)), lw=np.clip(0.2 + 0.17 * (lt + 9), 0.2, 1.1), capstyle="butt", zorder=2)); wells(b, 1.4)
for sp in b.spines.values(): sp.set_edgecolor("#2a6fdb")
b.set_title("(b) log T per segment", fontsize=6.6, pad=3, loc="left")
c = ST.axes(fig, xc, ya, wz, hz); c.set_xlim(XL); c.set_ylim(YL); c.set_aspect("equal"); c.set_xticks([]); c.set_yticks([]); pops(c, 1.3); wells(c, 1.4)
for sp in c.spines.values(): sp.set_edgecolor("#2a6fdb")
c.set_title("(c) fracture populations", fontsize=6.6, pad=3, loc="left")
fig.legend([plt.Line2D([], [], color=col, lw=1.4) for _, _, col, _ in GRP] + [plt.Line2D([], [], color="#444444", lw=0.6, marker="o", ms=2, mfc="white", mec="#222222")],
           [g[0] for g in GRP] + ["boreholes, packed intervals"], loc="center", bbox_to_anchor=(0.5, 18.5 / H), ncol=5, fontsize=5.8, frameon=False,
           handlelength=1.6, columnspacing=1.4)
cb = ST.axes(fig, xb, 9.0, wz * 2 + 4, 2.0); bar = fig.colorbar(plt.cm.ScalarMappable(nrm, cm), cax=cb, orientation="horizontal", extend="both")
bar.set_label("log T of each segment (m²/s), panel (b)", fontsize=6.0); bar.ax.tick_params(labelsize=5.8); bar.outline.set_edgecolor(ST.SPC)
fig.text(xa / W, (H - 2.5) / H, f"Base geometry G1 (log-based orientation, upper-bound intensity), seed {SEED}, at the conditioned state of step A: shift +3.0, H 20 m,\n"
         "line source, no element multipliers, interval T from the pre-stimulation pulse tests. Panels (b, c): 61 m × 61 m around the borehole array (blue frame).",
         fontsize=6.0, color=ST.INK2, va="top")
ST.save(fig, STEM)
for nm, f, _, _ in GRP:
    k = f(d["el"]) & k0; print(nm, "fractures", len(np.unique(d["fid"][k])), "length", round(float(d["ln"][k].sum())), "median logT", round(float(np.median(d["lT"][k])), 2))
print("fixed-pressure nodes", int(d["nfix"]))
