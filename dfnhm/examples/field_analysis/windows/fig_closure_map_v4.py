"""v4 (26 Dec): PRP1-2 label in b moved clear with a leader line. v3: INJ2-5 label off SBH4, PRP1-2 / INJ2-2 labels in b separated. v2: FBS1 label and INJ2-5 label moved off the markers. Where transmissivity fell and where the rock was left in residual compression (26 Dec 2026, descriptive; Bernard 01:24).
a, section view (site_geom plane, as the seismicity figure): interval change of log T (adopted equal-compliance pulse refit; triangles =
stimulated, circles = not stimulated; the three closing intervals ringed), FBG sensors coloured by cumulative residual strain over the six
stimulations (out/deform_v1; filled = within 3 m of the plane, open = farther), projected events faint, boreholes.
b, interval change of log T vs median cumulative residual strain of the sensors within 5 m (out/closestrain_v1.json, r5); 10 m in grey.
Positive strain taken as extension (not stated in the data readme). "Compaction" is not measured directly: the map shows T decreases and
compressive residual strain only.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_closure_map_v4.py -> figures_out/paper/fig_closure_map_v4.png"""
import os, sys, re, json, numpy as np, pandas as pd
NM = lambda iv: re.sub(r'p(\d)$', r'-\1', iv).upper()
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_closure_map_v4"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [os.path.join(EX, "field_analysis"), os.path.join(ROOT, "isc_in", "src", "scripts")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
import isc_style as ST
cwd = os.getcwd(); os.chdir(os.path.join(ROOT, "isc_in", "src")); from gts_geom import load; bh, _, _ = load(); os.chdir(cwd)
G = json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json"))); c0 = np.array(G["c0"]); Vt = np.array(G["Vt"])
pr = lambda X: (lambda P: (np.c_[P[:, 1], -P[:, 0]], np.abs(P[:, 2])))((np.atleast_2d(X) - c0) @ Vt.T)
RF = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0); M = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "interval_midpoints.csv"), index_col=0)
SEN = pd.read_csv(os.path.join(EX, "out", "deform_v1", "sensors.csv")); R = pd.read_csv(os.path.join(EX, "out", "deform_v1", "residual.csv"))
cum = R[R.kept].groupby("sensor").d_eps.sum(); SEN["cum"] = SEN.sensor.map(cum)
cat = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "seismic_catalogue_viewer.csv")).dropna(subset=["MA"]); E, Eo = pr(cat[["x", "y", "z"]].values.astype(float))
CS = json.load(open(os.path.join(EX, "out", "closestrain_v1.json"))); CLOSING = ["inj2p5", "prp1p1", "inj2p2"]
ST.apply(); W, H = 180, 104; fig = ST.figure(W, H); a = ST.axes(fig, 6, 16, 92, 82); b = ST.axes(fig, 120, 30, 54, 54)
for k, v in bh.items():
    if k in ("SBH1", "SBH3"): continue
    p, _ = pr(v); a.plot(p[:, 0], p[:, 1], color="#cfcfcf", lw=0.8, zorder=1); a.text(p[-1, 0] + (2.2 if k == "FBS1" else 0), p[-1, 1] - 0.8, k, fontsize=5.4, color="#8a8a8a", ha="center", va="top")
keep = Eo < 3; a.scatter(E[keep, 0], E[keep, 1], s=0.8, c="#b9a8d4", lw=0, alpha=0.35, zorder=1.2, rasterized=True)
SC = LinearSegmentedColormap.from_list("st", ["#1f4e9a", "#8fb3e0", "#e6e6e6", "#e0a37a", "#9a3d10"]); nS = TwoSlopeNorm(0, -20, 20)
ps, po = pr(SEN[["x", "y", "z"]].values); inpl = po <= 3
a.scatter(ps[inpl, 0], ps[inpl, 1], s=16, c=SEN.cum[inpl].clip(-20, 20), cmap=SC, norm=nS, edgecolor="#555555", lw=0.3, zorder=3)
a.scatter(ps[~inpl, 0], ps[~inpl, 1], s=12, facecolor="none", edgecolor=SC(nS(SEN.cum[~inpl].clip(-20, 20))), lw=0.8, zorder=2.5)
TC = LinearSegmentedColormap.from_list("t", ["#d95f02", "#f3c9a6", "#eeeeee", "#9fd3bf", "#1b9e77"]); nT = TwoSlopeNorm(0, -1, 2.5)
for iv, r in RF.dropna(subset=["dlogT_refit"]).iterrows():
    if iv not in M.index: continue
    p, _ = pr(M.loc[iv, ["x", "y", "z"]].values.astype(float)); p = p[0]
    a.scatter(*p, s=38, marker="^" if r.stimulated else "o", c=[TC(nT(r.dlogT_refit))], edgecolor=ST.INK, lw=0.5, zorder=5)
    if iv in CLOSING: a.scatter(*p, s=150, facecolor="none", edgecolor="#d95f02", lw=1.2, zorder=4); a.annotate(f"{NM(iv)}\n{r.dlogT_refit:+.2f}", p, xytext={"prp1p1": (-34, 5), "inj2p5": (-44, -18)}.get(iv, (6, -4)), textcoords="offset points", fontsize=5.4, color="#a64a00")
a.set_aspect("equal"); a.set_xlim(-17, 19); a.set_ylim(-27, 9); a.set_xticks([]); a.set_yticks([]); a.axis("off")
a.plot([-16, -11], [-26, -26], color=ST.INK, lw=1.1); a.text(-13.5, -25.5, "5 m", fontsize=5.6, ha="center", va="bottom")
c1 = fig.add_axes([10 / W, 9 / H, 36 / W, 1.6 / H]); cb = plt.colorbar(plt.cm.ScalarMappable(nT, TC), cax=c1, orientation="horizontal"); cb.set_label("interval Δlog T (refit)", fontsize=5.6, labelpad=1); cb.ax.tick_params(labelsize=5.4, length=1.5)
c2 = fig.add_axes([56 / W, 9 / H, 36 / W, 1.6 / H]); cb2 = plt.colorbar(plt.cm.ScalarMappable(nS, SC), cax=c2, orientation="horizontal"); cb2.set_label("sensor residual strain, sum (µε; blue = compression)", fontsize=5.6, labelpad=1); cb2.ax.tick_params(labelsize=5.4, length=1.5)
a.legend([plt.Line2D([], [], marker="^", ls="", mfc="#cccccc", mec=ST.INK, ms=5), plt.Line2D([], [], marker="o", ls="", mfc="#cccccc", mec=ST.INK, ms=5), plt.Line2D([], [], marker="o", ls="", mfc="none", mec="#d95f02", ms=9, mew=1.2),
          plt.Line2D([], [], marker="o", ls="", mfc="#999999", mec="#555555", ms=4), plt.Line2D([], [], marker="o", ls="", mfc="none", mec="#999999", ms=4)],
         ["stimulated interval", "not stimulated", "T decreased (≤ −0.3 log)", "FBG sensor, ≤ 3 m from plane", "FBG sensor, farther"], fontsize=5.2, loc="upper right", frameon=False)
ST.letter(a, "a", dx_mm=-1, dy_mm=-4); a.set_title("T decreases and residual strain, section view", fontsize=6.6, pad=2)
for rk, col, z in (("r10", "#b0b0b0", 2), ("r5", ST.INK, 3)):
    for iv, x in CS[rk]["intervals"].items():
        if x["median_cum"] is None: continue
        b.scatter(x["median_cum"], x["dlogT"], s=22 if rk == "r5" else 14, c=("#d95f02" if iv in CLOSING else col), edgecolor="white" if rk == "r5" else "none", lw=0.4, zorder=z, marker="o" if rk == "r5" else "s")
        if rk == "r5": b.annotate(NM(iv), (x["median_cum"], x["dlogT"]), xytext={"prp1p2": (-40, -14), "inj2p2": (-6, -10)}.get(iv, (3, 2)), textcoords="offset points", fontsize=5.0, color=ST.INK2, arrowprops=(dict(arrowstyle="-", lw=0.4, color=ST.INK2, shrinkA=0, shrinkB=2) if iv == "prp1p2" else None))
b.axhline(0, color=ST.INK2, lw=0.5); b.axvline(0, color=ST.INK2, lw=0.5); b.set_xscale("symlog", linthresh=5); b.set_xlim(-300, 30); b.set_xticks([-100, -10, 0, 10]); b.set_xticklabels(["−100", "−10", "0", "10"]); b.minorticks_off(); b.set_xlabel("median residual strain of nearby sensors (µε)"); b.set_ylabel("interval Δlog T (refit)")
b.set_title("not-stimulated intervals", fontsize=6.6, pad=2); ST.letter(b, "b")
b.legend([plt.Line2D([], [], marker="o", ls="", mfc=ST.INK, mec="white", ms=4.5), plt.Line2D([], [], marker="s", ls="", mfc="#b0b0b0", mec="none", ms=3.8), plt.Line2D([], [], marker="o", ls="", mfc="#d95f02", mec="white", ms=4.5)],
         ["sensors within 5 m", "within 10 m", "closing interval"], fontsize=5.2, loc="upper right", frameon=False)
fig.text(120 / W, 16 / H, "Blue / negative = compression (positive taken as extension).\nOnly 3 closing intervals; PRP1-1 has no sensor within 5 m.\nPRP2-2 (largest gain) sits in strong compression.", fontsize=5.4, color=ST.INK2, va="top")
ST.save(fig, STEM)
