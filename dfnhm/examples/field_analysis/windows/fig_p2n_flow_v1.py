"""Figure (23 Dec 2026; descriptive): which fractures conduct the flow of the pre-stimulation field tests in the step-2 (P2N) M-B networks
at 80 m (tag p2n-80m-results-20261223), best start of networks 32 and 33 (the two that pass one acceptance criterion each).
Per source (INJ1-1, INJ1-4, INJ2-4), transient test at the field rate and duration; per segment the time-integrated flow T |dp|
(= |q| x length) as a share of the total; borehole segments excluded. Baseline only: no stimulation is applied here.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_p2n_flow_v1.py -> figures_out/paper/fig_p2n_flow_v1.png/.pdf"""
import os, sys, json, glob, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, os.path.join(EX, "field_analysis"), os.path.dirname(EX)]
ROOT = os.path.abspath(os.path.join(EX, "..", "..")); STEM = os.path.join(ROOT, "figures_out", "paper", "fig_p2n_flow_v1"); assert not os.path.exists(STEM + ".png")
import p2n_core as C
O = os.path.join(EX, "out", "p2n", "mb"); cal = json.load(open(os.path.join(O, "2a_choice.json"))); I = C.setup_env("mb", cal, 80)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, LinearSegmentedColormap
import isc_style as ST
SEEDS, SRCS = [32, 33], ["inj1p1", "inj1p4", "inj2p4"]; XL, YL = (21.0, 63.0), (22.0, 83.0)
NM = lambda s: s[:3].upper() + s[3] + "-" + s[-1]
R = {}
for sd in SEEDS:
    b0 = min([json.load(open(f)) for f in glob.glob(os.path.join(O, "2b", f"fit_r{sd}_s*.json"))], key=lambda r: r["cost"]); x = np.array(b0["x"])
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; b, s = fw.properties(x[:9], x[9:18], 0.0); sol = fw.LT(fw.m, b=b, s=s)
    X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); bh = np.asarray(fw.S["bh"], bool); T = b ** 3 / (12 * fw.m.fluid.mu)
    fid = np.asarray(net.seg_fid); ln = np.asarray(net.seg_len, float)
    for src in SRCS:
        q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
        _, rec = sol.run(t, q={net.wells[src]: Q}, record=list(sol.free)); P = np.zeros((len(t), len(X))); P[:, sol.free] = rec
        V = np.where(bh, 0.0, np.trapezoid(T[None, :] * np.abs(P[:, si] - P[:, sj]), t, axis=0)); sh = V / V.sum()
        Vf = np.bincount(fid, V, fid.max() + 1); o = np.argsort(-Vf); n90 = int(np.searchsorted(np.cumsum(Vf[o]) / Vf.sum(), 0.9)) + 1
        nf = int((np.bincount(fid[~bh], ln[~bh], fid.max() + 1) > 0).sum())
        R[(sd, src)] = dict(seg=np.stack([X[si], X[sj]], 1), sh=sh, bh=bh, n90=n90, nf=nf, wells={k: X[v] for k, v in net.wells.items()})
ST.apply(); W, H = 180, 170; fig = ST.figure(W, H)
cm = LinearSegmentedColormap.from_list("f", ["#c6dbef", "#6baed6", "#2171b5", "#08306b"]); nrm = LogNorm(1e-4, 1e-1)
w = 50.0; h = w * (YL[1] - YL[0]) / (XL[1] - XL[0]) * 0.97
h = 62.0; w = h * (XL[1] - XL[0]) / (YL[1] - YL[0])
for r, sd in enumerate(SEEDS):
    for c, src in enumerate(SRCS):
        d = R[(sd, src)]; ax = ST.axes(fig, 14 + c * (w + 14), 93 - r * (h + 9), w, h)
        ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        bg = ~d["bh"]; ax.add_collection(LineCollection(d["seg"][bg], colors="#d9d9d9", lw=0.3, zorder=1))
        ax.add_collection(LineCollection(d["seg"][d["bh"]], colors="#555555", lw=0.6, zorder=4))
        k = bg & (d["sh"] >= 1e-4); o = np.argsort(d["sh"][k])
        ax.add_collection(LineCollection(d["seg"][k][o], colors=cm(nrm(d["sh"][k][o])), lw=0.5 + 1.6 * (np.log10(d["sh"][k][o]) + 4) / 3, capstyle="round", zorder=3))
        for kk, p in d["wells"].items(): ax.plot(*p, "o", ms=1.4, mfc="white", mec="#222222", mew=0.35, zorder=5)
        ax.plot(*d["wells"][src], "*", ms=5, mfc="#ffd21a", mec="#222222", mew=0.4, zorder=6)
        ax.text(0.03, 0.02, f"90 % of flow in {d['n90']} of\n{d['nf']} fractures", transform=ax.transAxes, fontsize=5.4, color=ST.INK2, va="bottom",
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6), zorder=7)
        if r == 0: ax.set_title(f"injection at {NM(src)}", fontsize=6.8, pad=3)
        if c == 0: ax.set_ylabel(f"network {sd}", fontsize=6.8)
        ST.letter(ax, "abcdef"[r * 3 + c], dx_mm=-3.5, dy_mm=1.5)
cb = ST.axes(fig, 14 + 0.5 * w, 12.0, 2 * w + 14, 2.2); bar = fig.colorbar(plt.cm.ScalarMappable(nrm, cm), cax=cb, orientation="horizontal", extend="both")
bar.set_label("share of the test's time-integrated flow carried by the segment", fontsize=6.4); bar.ax.tick_params(labelsize=5.8); bar.outline.set_edgecolor(ST.SPC)
fig.text(14 / W, 167 / H, "Step-2 M-B networks without the tunnel (80 m domain, best fits), pre-stimulation field tests. Grey: fractures without significant flow;\n"
         "dark grey: boreholes; circles: intervals; star: source. Baseline only (no stimulation applied).", fontsize=6.2, color=ST.INK2, va="top")
ST.save(fig, STEM)
for k, d in R.items(): print(k, d["n90"], d["nf"])
