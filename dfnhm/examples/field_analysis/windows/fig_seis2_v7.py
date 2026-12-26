"""v7 = v6 with a shorter panel-b legend kept in the empty lower right. v6 = v5 with thin per-network curves behind the pooled ones in panel b (Bernard 01:07). v5 = v4 with the panel-b note moved off the curves. v4 = v3 with layout fixes (panel a moved right, panel c note at the lower left); reads the display distances written by v3
(out/seis2_v1_display/pooled.json) instead of recomputing them. v3 notes follow.
v3 (26 Dec 2026, Bernard 01:03: keep panel b, replace panel a). Same analysis as seis2_prereg.md A, shown differently:
a, map of network 27: projected events (all six stimulations, within +-3 m of the section) and the K9o bridges, zoomed on the site;
b, distance from segment to the nearest event, pooled over the 9 field-like networks: bridges vs the distance-matched sealed segments
(each null segment weighted so that its 1 m distance-to-interval bins match the bridges', i.e. the expectation of the stratified null of A);
c, seismic efficiency vs adopted interval gain (as v2 panel b, from out/seis2_v1/b_table.csv).
The per-network test results (out/seis2_v1, 8/9 networks p < 0.05) are quoted, not recomputed. Distances recomputed here for display.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_seis2_v3.py -> figures_out/paper/fig_seis2_v3.png + out/seis2_v1_display/pooled.json"""
import os, sys, json, numpy as np, pandas as pd
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seis2_v7"); OUTJ = os.path.join(EX, "out", "seis2_v1_display", "pooled.json")
assert not os.path.exists(STEM + ".png"); SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
def job(seed):
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    from scipy.spatial import cKDTree
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, seed); net = M.fw.m.net; m = M.fw.m; Z = M.fw.Z
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{seed}.npz")); bh = z["bh"].astype(bool)
    X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); mid = 0.5 * (X[si] + X[sj]); TL = np.log10(m.fluid.rho_g * z["b_pre"] ** 3 / (12 * m.fluid.mu))
    EV = np.vstack([e for e in Z.EV.values() if len(e)]); dev = cKDTree(EV).query(mid)[0]; INJ = np.array([Z.XY[Z.INJ[h]] for h in Z.ORDER]); dinj = cKDTree(INJ).query(mid)[0]
    br = (np.abs(z["b_K9o"] - z["b_pre"]) > 1e-12) & ~bh; pool = (TL <= -14.5) & ~bh & ~br; bins = np.floor(dinj).astype(int)
    need = pd.Series(bins[br]).value_counts(); wts = np.zeros(len(si))
    for b, k in need.items():
        c = pool & (bins == b)
        if c.sum(): wts[c] = k / c.sum()
    out = dict(seed=seed, d_br=dev[br].tolist(), d_null=dev[wts > 0].tolist(), w_null=wts[wts > 0].tolist())
    if seed == 27:
        W = {k: X[int(v)].tolist() for k, v in net.wells.items()}; lo = INJ.min(0) - 12; hi = INJ.max(0) + 12
        inb = ((mid >= lo) & (mid <= hi)).all(1) & ~bh
        out.update(map=dict(seg=np.stack([X[si[inb]], X[sj[inb]]], 1).tolist(), br=br[inb].tolist(), sealed=(TL[inb] <= -14.5).tolist(), ev=EV[((EV >= lo) & (EV <= hi)).all(1)].tolist(), lo=lo.tolist(), hi=hi.tolist(),
                        wells={k: v for k, v in W.items() if (np.array(v) >= lo).all() and (np.array(v) <= hi).all()}, inj=INJ.tolist()))
    return out
R = json.load(open(OUTJ))
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import isc_style as ST
S = json.load(open(os.path.join(EX, "out", "seis2_v1", "summary.json"))); B = pd.read_csv(os.path.join(EX, "out", "seis2_v1", "b_table.csv"))
ST.apply(); W_, H_ = 180, 74; fig = ST.figure(W_, H_)
a = ST.axes(fig, 10, 14, 50, 50); b = ST.axes(fig, 74, 14, 42, 50); c = ST.axes(fig, 132, 14, 44, 50)
mp = R[0]["map"]; seg = np.array(mp["seg"]); brm = np.array(mp["br"]); sea = np.array(mp["sealed"]); ev = np.array(mp["ev"])
a.add_collection(LineCollection(seg[~sea], colors="#d6d6d6", lw=0.4, zorder=1)); a.add_collection(LineCollection(seg[sea & ~brm], colors="#ececec", lw=0.3, zorder=0.5))
a.scatter(ev[:, 0], ev[:, 1], s=1.2, c="#7b5ea7", alpha=0.35, lw=0, zorder=2, rasterized=True)
a.add_collection(LineCollection(seg[brm], colors="#e66101", lw=2.2, zorder=4))
inj = np.array(mp["inj"]); a.plot(inj[:, 0], inj[:, 1], "v", ms=4, mfc=ST.INK, mec="white", mew=0.5, zorder=5)
a.set_xlim(mp["lo"][0], mp["hi"][0]); a.set_ylim(mp["lo"][1], mp["hi"][1]); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
x0, y0 = mp["lo"][0] + 2, mp["lo"][1] + 2; a.plot([x0, x0 + 5], [y0, y0], color=ST.INK, lw=1.2); a.text(x0 + 2.5, y0 + 0.8, "5 m", fontsize=5.6, ha="center")
a.set_title("network 27: bridges and events", fontsize=6.6, pad=3); ST.letter(a, "a")
a.legend([plt.Line2D([], [], color="#e66101", lw=2.2), plt.Line2D([], [], marker="o", ls="", color="#7b5ea7", ms=2.5), plt.Line2D([], [], marker="v", ls="", mfc=ST.INK, mec="white", ms=4)],
         ["bridge", "event (projected)", "stimulated interval"], fontsize=5.2, loc="upper left", bbox_to_anchor=(0, -0.01), ncol=3, frameon=False, handletextpad=0.2, columnspacing=0.6)
db = np.concatenate([r["d_br"] for r in R]); dn = np.concatenate([r["d_null"] for r in R]); wn = np.concatenate([r["w_null"] for r in R])
xs = np.linspace(0, 6, 300); cb = [(db <= x).mean() for x in xs]; cn = [wn[dn <= x].sum() / wn.sum() for x in xs]
for r in R:
    d1, d0, w0 = np.array(r["d_br"]), np.array(r["d_null"]), np.array(r["w_null"])
    b.plot(xs, [(d1 <= x).mean() for x in xs], color="#e66101", lw=0.5, alpha=0.35, zorder=1); b.plot(xs, [w0[d0 <= x].sum() / w0.sum() for x in xs], color="#8a8a8a", lw=0.5, alpha=0.35, zorder=1)
b.plot(xs, cn, color="#8a8a8a", lw=1.6, zorder=3, label="sealed segments, distance-matched"); b.plot(xs, cb, color="#e66101", lw=2.0, zorder=4, label="bridges")
b.set_xlim(0, 6); b.set_ylim(0, 1); b.set_xlabel("distance to nearest event (m)"); b.set_ylabel("cumulative fraction of segments")
b.legend([plt.Line2D([], [], color="#e66101", lw=2.0), plt.Line2D([], [], color="#8a8a8a", lw=1.6), plt.Line2D([], [], color="#8a8a8a", lw=0.5, alpha=0.6)], ["bridges (pooled)", "sealed, matched (pooled)", "single networks"], fontsize=5.4, loc="lower right", frameon=False, handlelength=1.6); b.axvline(1, color=ST.INK2, lw=0.5, ls=(0, (2, 2)))
b.text(0.40, 0.52, f"9 networks pooled\nwithin 1 m: {np.mean(db <= 1):.2f} vs {wn[dn <= 1].sum() / wn.sum():.2f}\ncloser in {S['A']['n_p_lt_005']}/9 networks", transform=b.transAxes, fontsize=5.6, va="top")
b.set_title("bridges lie closer to events", fontsize=6.6, pad=3); ST.letter(b, "b")
COL = {"S1": "#e66101", "S3": "#2e8b3a"}
for _, r in B.iterrows():
    c.plot(r.log_eta, r.gain, "o" if r.zone.startswith("S1") else "D", color=COL[r.zone[:2]], ms=5, mec="white", mew=0.5)
    c.annotate(r.hs, (r.log_eta, r.gain), xytext=((-14, -9) if r.hs == "HS4" else (4, 3)), textcoords="offset points", fontsize=5.4, color=ST.INK2)
c.set_xlabel("seismic efficiency log10(ΣM$_0$ / G V)"); c.set_ylabel("interval gain Δlog T"); c.set_xlim(-6.4, -3.6); c.set_ylim(0, 2.4)
c.text(0.04, 0.96, f"medians\nS1: $10^{{{S['B']['S1']['median_log_eta']:.1f}}}$, +{S['B']['S1']['median_gain']:.2f}\nS3: $10^{{{S['B']['S3']['median_log_eta']:.1f}}}$, +{S['B']['S3']['median_gain']:.2f}\nρ = {S['B']['rho']:.2f}, n = 6",
       transform=c.transAxes, fontsize=5.6, va="top")
c.set_title("S1 gained more with less moment", fontsize=6.6, pad=3); ST.letter(c, "c")
fig.text(10 / W_, 3 / H_, "Events within ±3 m of the model section, projected; bridges placed geometrically (K9o). c: MA taken as Mw, G = 20 GPa (scales η only).", fontsize=5.2, color=ST.INK2)
ST.save(fig, STEM)
