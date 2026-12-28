"""fig_xh_mean_field_v1 (28 Dec 2026, DESCRIPTIVE; Bernard 11:36 "Ok" to overlaying field changes on the mean maps).
Per source (INJ1-4, INJ1-1, INJ2-4): background = ensemble-mean change of log10(dp/dp_source) at t = 1000 s (out/xh_mean_v2, grey scale,
context only); markers at the monitoring intervals = onset change dlog D_app, field (large circle) and model median over the 9 networks
(small inner dot), same colour scale (out/xh_transient_v2/pairs.csv). Interval positions from the network-27 model (fixed geometry).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_xh_mean_field_v1.py"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import isc_style as ST, p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
net = C.Model(I, 27).fw.m.net; X = np.asarray(net.nodes)
IN = os.path.join(EX, "out", "xh_mean_v2"); SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; g = json.load(open(os.path.join(IN, "s27.json"), encoding="utf-8"))["grid"]
NX, NY = g["nx"], g["ny"]; D = {s: np.load(os.path.join(IN, f"s{s}.npz")) for s in SEEDS}
OK = np.mean([D[s]["occ"] for s in SEEDS], 0) >= 3 / 9; S1 = np.mean([D[s]["s1_cells"] for s in SEEDS], 0); S3 = np.mean([D[s]["s3_cells"] for s in SEEDS], 0)
P = pd.read_csv(os.path.join(EX, "out", "xh_transient_v2", "pairs.csv"))
SRC = ["inj1p4", "inj1p1", "inj2p4"]; LAB = {"inj1p4": "INJ1-4 (S3.1)", "inj1p1": "INJ1-1 (S1.2)", "inj2p4": "INJ2-4"}
def gx(w): p = X[int(net.wells[w])]; return p[0] - g["x0"], p[1] - g["y0"]
def lab(w): return w[:3].upper() + w[3] + "-" + w[-1]
OFF = {'prp2p2': (0, -9, 'center'), 'inj2p3': (-4, 3, 'right')}
ST.apply(); INK = "#222222"; V = 0.8; norm = TwoSlopeNorm(0, -V, V); cmap = plt.get_cmap("RdBu_r")
WXY = np.array([gx(w) for w in net.wells if w.startswith(('inj', 'prp'))]); lo, hi = WXY.min(0) - 5, WXY.max(0) + 5; XA, YA = (lo[0], hi[0]), (lo[1], hi[1])
pw = 48.0; ph = pw * (YA[1] - YA[0]) / (XA[1] - XA[0]); fig = ST.figure(180, ph + 28); out = {}
for c, src in enumerate(SRC):
    ax = ST.axes(fig, 6 + c * (pw + 5), 11, pw, ph)
    A = []
    for st in ("pre", "post"):
        K = np.log10(np.stack([D[s][f"trn_{src}_{st}_2"].astype(float) for s in SEEDS]))
        with np.errstate(all="ignore"): A.append(np.where(OK, np.nanmean(K, 0), np.nan))
    ax.imshow(A[1] - A[0], origin="lower", extent=(0, NX, 0, NY), cmap="Greys", vmin=-0.2, vmax=1.0, interpolation="nearest", alpha=0.8)
    for Zc, col in ((S1, "#e66101"), (S3, "#2e8b3a")): ax.contour(np.arange(NX) + 0.5, np.arange(NY) + 0.5, Zc, [0.5], colors=col, linewidths=0.45)
    sx, sy = gx(src); ax.plot(sx, sy, marker="*", ms=9, mfc="white", mec=INK, mew=0.7, zorder=6)
    Q = P[(P.source == src) & np.isfinite(P.f_on) & np.isfinite(P.m_on)]; out[src] = {}
    for _, r in Q.iterrows():
        x, y = gx(r.obs); ax.scatter(x, y, s=44, color=cmap(norm(r.f_on)), edgecolor=INK, lw=0.5, zorder=7)
        ax.scatter(x, y, s=7, color=cmap(norm(r.m_on)), edgecolor=INK, lw=0.35, zorder=8); ax.annotate(lab(r.obs), (x, y), xytext=OFF.get(r.obs, (4, 3, 'left'))[:2], textcoords='offset points', ha=OFF.get(r.obs, (4, 3, 'left'))[2], fontsize=4.6, color=INK, zorder=9, bbox=dict(fc='white', ec='none', pad=0.3, alpha=0.85)); out[src][r.obs] = dict(field=float(r.f_on), model=float(r.m_on))
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlim(*XA); ax.set_ylim(*YA); ax.set_title(f"{LAB[src]}  (n = {len(Q)})", fontsize=7)
cax = ST.axes(fig, 6 + 3 * (pw + 5) - 1, 15, 2.0, ph - 8); cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
cb.ax.tick_params(labelsize=5.6, length=1.5); cb.outline.set_linewidth(0.4); cb.set_label("onset Δlog D$_{app}$ (post − pre)", fontsize=6)
fig.text(0.5, 1 - 3 / (ph + 28), "Where the field and the model gain: onset diffusivity change at each monitoring interval", ha="center", va="top", fontsize=7.5)
fig.text(0.5, 2.5 / (ph + 28), "large circle: field; inner dot: model (median of 9 networks); grey: mean model change of log dp/dp$_{source}$ at 10³ s (darker = larger); ★ source",
         ha="center", va="bottom", fontsize=5.8, color=INK)
ST.save(fig, os.path.join(os.environ.get("XHM_DRYDIR") or os.path.join(ROOT, "figures_out", "paper"), "fig_xh_mean_field_v1")); plt.close(fig)
json.dump(out, open(os.path.join(os.environ.get("XHM_DRYDIR") or IN, "field_overlay_v1.json"), "x", encoding="utf-8"), indent=1)
