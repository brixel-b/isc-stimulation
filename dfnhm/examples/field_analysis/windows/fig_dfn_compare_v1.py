"""Figure (23 Dec 2026; descriptive): one realisation (seed 36) of the M-B, v15 and v16 networks, at the common prior centre of the
v16 pre-check (M-B Phase 2a: M14_SHIFT +2.5, H 40 m, line source; element multipliers 0; 80 m fixed-pressure edge, no tunnel).
  M-B : GEN v13, sealed fractures carry flow (SEALED_IMP 0)
  v15 : GEN v15 (orientation, intensity profile, sealed fractions from the logs), sealed fractures impermeable (SEALED_IMP 1)
  v16 : GEN v15, sealed fractures carry flow (Bernard 11:03), damage-zone maximum length 16 m (middle of the pre-check grid)
Seed 36 is the only seed admissible in v16 (lmax 8 and 16 m); n0 = 3 silent pairs in M-B and v15.
Row 1: fractures by population; row 2: log T per segment, T = rho g b^3 / (12 mu) from fw.properties (same transmissivity rules in all).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_dfn_compare_v1.py   (builds the networks in subprocesses, then plots)
                                                    -> figures_out/paper/fig_dfn_compare_v1.png/.pdf"""
import os, sys, json, subprocess, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
CACHE = os.path.join(EX, "out", "fig_dfn_compare_v1"); SEED = 36
VARS = dict(mb=("mb", {}), v15=("v15", dict(GEN="v15", SEALED_IMP="1")), v16=("v15", dict(GEN="v15", SEALED_IMP="0", DZ_LMAX="16")))

def build(var):
    fn = os.path.join(CACHE, f"{var}_r{SEED}.npz"); assert not os.path.exists(fn)
    model, extra = VARS[var]; os.environ.update(extra); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    cal = json.load(open(os.path.join(EX, "out", "p2n", "mb", "2a_choice.json"))); I = C.setup_env(model, cal, 80); os.environ.update(extra)
    M = C.Model(I, SEED); fw = M.fw; net = fw.m.net; u = fw.u
    import concept_model_v15 as CM, sitesec_v15 as SS
    assert CM.GEN == ("v13" if var == "mb" else "v15") and SS.SEALED_IMP == (var == "v15"), (CM.GEN, SS.SEALED_IMP)
    b, s = fw.properties(np.zeros(9), np.zeros(9), 0.0)
    X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(si); ln = np.asarray(net.seg_len)
    segel = np.full(n, -2)
    for e in sorted(set(fw.el)):
        w = np.bincount(u["sid"], u["l"] * (fw.el == e), n); segel = np.where(w > 0.5 * ln, e, segel)
    fid = np.asarray(net.seg_fid); sealed = np.asarray(net.fr.sealed)[fid]
    os.makedirs(CACHE, exist_ok=True)
    np.savez(fn, seg=np.stack([X[si], X[sj]], 1), lT=np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)), bh=np.asarray(fw.S["bh"], bool),
             el=segel, sealed=sealed, ln=ln, fid=fid, wn=np.array(list(net.wells)), wx=np.array([X[v] for v in net.wells.values()]))

if len(sys.argv) > 1:
    build(sys.argv[1]); sys.exit()
for v in VARS:
    if not os.path.exists(os.path.join(CACHE, f"{v}_r{SEED}.npz")):
        r = subprocess.run([sys.executable, os.path.abspath(__file__), v], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-3000:]

STEM = os.path.join(ROOT, "figures_out", "paper", "fig_dfn_compare_v1"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize, LinearSegmentedColormap
import isc_style as ST
D = {v: dict(np.load(os.path.join(CACHE, f"{v}_r{SEED}.npz"))) for v in VARS}
XL, YL = (21.0, 63.0), (22.0, 83.0)
TITLE = dict(mb="M-B", v15="v15", v16="v16")
SUB = dict(mb="hand-set orientations; sealed carry flow", v15="orientations from logs; sealed impermeable",
           v16="orientations from logs; sealed carry flow;\ndamage-zone fractures up to 16 m (8 m before)")
GRP = [("background", lambda e: e == -1, "#b0b0b0", 0.35), ("damage zone S1", lambda e: e == 6, "#e66101", 0.6),
       ("damage zone S3", lambda e: e == 7, "#2e8b3a", 0.6), ("fault-core traces", lambda e: (e >= 0) & (e <= 5), "#111111", 1.0)]
cm = LinearSegmentedColormap.from_list("t", ["#fee6ce", "#fdae6b", "#e6550d", "#7f2704"]); nrm = Normalize(-10, -4.5)
ST.apply(); W, H = 180, 182; fig = ST.figure(W, H)
h = 62.0; w = h * (XL[1] - XL[0]) / (YL[1] - YL[0]); gap = (W - 8 - 3 * w) / 2
y1, y2 = 99.0, 24.0
for i, v in enumerate(VARS):
    d = D[v]; x0 = 4 + i * (w + gap); k0 = ~d["bh"]
    for row, y in ((0, y1), (1, y2)):
        ax = ST.axes(fig, x0, y, w, h); ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        if row == 0:
            for nm, f, col, lw in GRP:
                k = f(d["el"]) & k0
                ax.add_collection(LineCollection(d["seg"][k], colors=col, lw=lw, capstyle="butt", zorder=3 if nm == "fault-core traces" else 2))
            fig.text((x0 + w / 2) / W, (y + h + 9.5) / H, TITLE[v], fontsize=7.2, fontweight="bold", ha="center", va="bottom")
            fig.text((x0 + w / 2) / W, (y + h + 5.0) / H, SUB[v], fontsize=5.4, color=ST.INK2, ha="center", va="bottom")
        else:
            imp = k0 & d["sealed"] & (d["lT"] < nrm.vmin - 1.5) if v == "v15" else np.zeros_like(k0)
            ax.add_collection(LineCollection(d["seg"][imp], colors="#c7d7ea", lw=0.3, capstyle="butt", zorder=1))
            k = k0 & ~imp; o = np.argsort(d["lT"][k]); seg, lt = d["seg"][k][o], d["lT"][k][o]
            ax.add_collection(LineCollection(seg, colors=cm(nrm(lt)), lw=np.clip(0.2 + 0.17 * (lt + 10), 0.2, 1.1), capstyle="butt", zorder=2))
        ax.add_collection(LineCollection(d["seg"][d["bh"]], colors="#444444", lw=0.6, zorder=4))
        for p in d["wx"]: ax.plot(*p, "o", ms=1.4, mfc="white", mec="#222222", mew=0.35, zorder=5)
        ST.letter(ax, "abcdef"[row * 3 + i], dx_mm=-1.0, dy_mm=1.5)
fig.legend([plt.Line2D([], [], color=c, lw=1.4) for _, _, c, _ in GRP] + [plt.Line2D([], [], color="#444444", lw=0.6, marker="o", ms=2, mfc="white", mec="#222222")],
           [g[0] for g in GRP] + ["boreholes, packed intervals"], loc="center", bbox_to_anchor=(0.5, (y1 - 5.5) / H), ncol=5, fontsize=5.8, frameon=False, handlelength=1.6, columnspacing=1.4)
cb = ST.axes(fig, 4 + w + gap - 10, 15.0, w + 20, 2.0); bar = fig.colorbar(plt.cm.ScalarMappable(nrm, cm), cax=cb, orientation="horizontal", extend="both")
bar.set_label("log T of each segment (m²/s); pale blue in (e): sealed, impermeable", fontsize=6.0); bar.ax.tick_params(labelsize=5.8); bar.outline.set_edgecolor(ST.SPC)
fig.text(4 / W, (H - 2.5) / H, f"One realisation (seed {SEED}) of each network at the same uncalibrated starting point (shift +2.5, no element multipliers),\n"
         "80 m domain without tunnel; view of the borehole array (42 m × 61 m). Same transmissivity rules in all three.", fontsize=6.0, color=ST.INK2, va="top")
ST.save(fig, STEM)
for v, d in D.items():
    k0 = ~d["bh"]; A = (XL[1] - XL[0]) * (YL[1] - YL[0])
    for nm, f, _, _ in GRP:
        k = f(d["el"]) & k0; nf = len(np.unique(d["fid"][k]))
        print(v, nm, "n_frac", nf, "length", round(float(d["ln"][k].sum())), "median logT", round(float(np.median(d["lT"][k])), 2) if k.any() else None)
    if v == "v15": print(v, "sealed impermeable share of length", round(float(d["ln"][k0 & d["sealed"]].sum() / d["ln"][k0].sum()), 3))
