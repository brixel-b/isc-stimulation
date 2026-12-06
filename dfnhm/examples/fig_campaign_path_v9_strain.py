"""Campaign time line: (a) cumulative located seismic events; (b) path through the six stimulations in mean dlog D over the usable
import os
interval pairs (v7 catalogue clouds, v8a, v9 held-out, v9 control; median and 16-84 % over realisations; field: dashed, after HS1).
Same broken time axis as campaign_overview (each stimulation on its own clock time, time between stimulations cut at //).
The path value after stimulation k is drawn at the shut-in time of k and held (step) until the next stimulation.
usage (from dfnhm/examples): python3 fig_campaign_path_v9.py <hs_x root> <seismic catalogue csv> <out stem>"""
import sys, glob, re, pickle, warnings, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.transforms as mtr
from matplotlib.patches import Rectangle
warnings.filterwarnings("ignore"); import analyse_v7 as V
SRC, CAT, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"
BLK, BLU, ORG, GRY = "#1a1a1a", "#257de0", "#f47230", "0.6"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.8, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
HSC = {"HS4": ("#8073ac", "S3.1"), "HS5": ("#542788", "S3.2"), "HS1": ("#f1b6da", "S1.3"), "HS2": ("#de77ae", "S1.2"),
       "HS3": ("#c51b7d", "S1.1"), "HS8": ("#8e0152", "S1.0")}
ORDER = V.ORDER; GAP = 0.07
# ---- time axis (identical to campaign_overview)
WIN = {}
for hs in ORDER:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0], usecols=["time_datenum"])
    WIN[hs] = (d.time_datenum.values[0], d.time_datenum.values[-1])
OFF, x0, breaks, xt = {}, 0.0, [], []
for hs in ORDER:
    a_, b_ = WIN[hs]; OFF[hs] = x0 - a_; xt.append(x0 + (b_ - a_)/2); x0 += (b_ - a_) + GAP; breaks.append(x0 - GAP/2)
breaks = breaks[:-1]; XMAX = x0 - GAP
X_ = lambda hs, t: t + OFF[hs]
# ---- path data (as fig_v9_key panel c)
def load(tag, mode): return {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, "rb")) for f in glob.glob(f"out/concept_campaign/site{tag}_parts/{mode}_[0-9]*.pkl")}
U, fD = V.U, V.fD; fm = fD[U].mean()
ENS = ((("_v7_main", "events"), GRY, "v7 catalogue"), (("_v9_test", "patch"), BLU, "v9"))
import pandas as _pd
_P = _pd.read_csv(str(__import__("pathlib").Path(__file__).resolve().parents[2] / "data") + "/cri_paired_D_v12.csv")
fS = np.log10(_P.S1/_P.S0).values; fsm = np.nanmean(fS[U])                                 # field mean dlog S_app, usable pairs
def path(X, i):
    s = sorted(X); Pp = np.array([[0] + [np.nanmean(V.arr(X, [sd], h, i)[0, U]) for h in ORDER] for sd in s])
    return np.nanmedian(Pp, 0), *np.nanpercentile(Pp, [16, 84], 0)
PATH, PATHS = {}, {}
for (t, m), c, nm in ENS:
    X = load(t, m); PATH[nm] = (c, *path(X, 1))
    PATHS[nm] = (c, *path(X, 2))                            # storativity path (v9 and control)
# ---- figure
fig, bx = plt.subplots(figsize=(110/25.4, 98/25.4))               # single panel, height = 2 x width
fig.subplots_adjust(left=0.155, right=0.72, top=0.96, bottom=0.27)
ax = bx.twinx(); ax.set_zorder(bx.get_zorder() - 1); bx.patch.set_visible(False)   # third axis: seismicity (offset right)
vx = bx.twinx(); vx.set_zorder(bx.get_zorder() - 2)                                     # secondary axis: cumulative injected volume
ax.spines["right"].set_position(("axes", 1.2))
cat = pd.read_csv(CAT, parse_dates=["time_utc"]).dropna(subset=["MA"])
cat["dn"] = cat.time_utc.map(pd.Timestamp.toordinal).values + 366 + (cat.time_utc.dt.hour*3600 + cat.time_utc.dt.minute*60 + cat.time_utc.dt.second).values/86400.0
CV = "#ff7f0e"; V0 = 0.0
for hs in ORDER:                                                       # cumulative injected volume (whole test-day log), m3
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0]).iloc[::5]
    t = d.time_datenum.values; q = d.cleaned_flow_lpm.values; V = V0 + np.cumsum(np.clip(q, 0, None)*np.diff(t, prepend=t[0])*1440)/1000.0
    vx.plot(X_(hs, t), V, c=CV, lw=1.1, alpha=0.85); V0 = V[-1]
# residual FBG strain per sensor at the end of each stimulation (last 2 min minus first 2 min of the test window, 30 s running median),
# drawn at the shut-in time; colour = 3D distance of the sensor to that test's injection interval (log, 3-30 m)
import h5py, os, sys as _s; _s.path.insert(0, "/home/claude/isc_in/src/scripts"); from gts_geom import load as _gl
from matplotlib.colors import LogNorm
_cwd = os.getcwd(); os.chdir("/home/claude/isc_in/src"); _bh, _, _ = _gl(); os.chdir(_cwd); HSI = pd.read_csv("/home/claude/isc_in/src/data/hs_injection_points.csv").set_index("hs")
DCM, DN = plt.get_cmap("viridis"), LogNorm(3, 30); RES = []
for b in (1, 2, 3):
    with h5py.File(f"{SRC}/HS4/HS4/FBG_strain_data/FBG_FBS{b}_strain_all_experiments.mat", "r") as h:
        tt = h["time"][:, 0]; Sg = h[f"STRAIN{b}"][:]; DD = h[f"DD{b}"][:, 0]
    P_ = _bh[f"FBS{b}"]; sb_ = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P_, axis=0), axis=1))]
    XS = np.array([[np.interp(d, sb_, P_[:, k]) for k in range(3)] for d in DD])
    for hs in ORDER:
        a_, b_ = WIN[hs]; m = (tt >= a_) & (tt <= b_); sm = pd.DataFrame(Sg[m]).rolling(31, center=True, min_periods=1).median().values
        t_ = tt[m]; i0 = t_ < t_[0] + 120/86400; i1 = t_ > t_[-1] - 120/86400
        res = np.nanmedian(sm[i1], 0) - np.nanmedian(sm[i0], 0)
        dist = np.linalg.norm(XS - HSI.loc[hs, ["x", "y", "z"]].values.astype(float), axis=1)
        for j in range(len(DD)): RES.append((hs, b, DD[j], dist[j], res[j]))
RES = pd.DataFrame(RES, columns=["hs", "fbs", "depth", "dist", "res"]); RES.to_csv(OUT + "_residual_strain.csv", index=False)
jit = np.random.default_rng(0); SUM = []; CF = "#3b5f6b"     # FBG summary colour (matches its axis)
SZ = lambda d: 3 + 32*np.clip(np.log(30/np.clip(d, 3, 30))/np.log(10), 0, 1)     # marker area: 35 at 3 m -> 3 at >= 30 m (log)
for hs in ORDER:
    g = RES[RES.hs == hs].sort_values("dist", ascending=False); xe_ = X_(hs, WIN[hs][1]) - 0.045
    mu, lo_, hi_ = g.res.mean(), g.res.min(), g.res.max(); SUM.append((hs, mu, lo_, hi_))
    ax.vlines(xe_, lo_, hi_, color=CF, lw=1.2, zorder=3); ax.hlines([lo_, hi_], xe_ - 0.012, xe_ + 0.012, color=CF, lw=1.0, zorder=3)
    ax.plot(xe_, mu, "o", mfc="white", mec=CF, mew=1.1, ms=4, zorder=4)
B1, B0 = 0.8, -0.4; A1 = 1.05*max(RES.res.max(), -RES.res.min()*B1/abs(B0));   # all S_app medians visible
ax.set_ylim(A1*B0/B1, A1); VT = 8.5; vx.set_ylim(VT*B0/B1, VT); vx.set_yticks([0, 2, 4, 6, 8])
vx.set_ylabel("cumulative injected volume (m³)", color=CV); vx.tick_params(axis="y", colors=CV)
for k_ in ("top", "left", "bottom"): vx.spines[k_].set_visible(False)
vx.spines["right"].set_color(SPC); vx.spines["right"].set_linewidth(0.8)
ax.set_ylabel("residual FBG strain at shut-in (µε),\nmean and range over 60 sensors", color="#3b5f6b"); ax.tick_params(axis="y", colors="#3b5f6b"); ax.axhline(0, c="0.75", lw=0.6, zorder=0); ax.set_yticks([-300, 0, 300, 600])
pd.DataFrame(SUM, columns=["hs", "mean", "min", "max"]).to_csv(OUT + "_residual_strain_summary.csv", index=False)
for hs, xm in zip(ORDER, xt):
    continue                                                          # experiment labels now on the x axis
    ax.text(xm, 1.13, hs, ha="center", va="bottom", fontsize=6, fontweight="bold", transform=ax.get_xaxis_transform())
    ax.text(xm, 1.03, HSC[hs][1], ha="center", va="bottom", fontsize=5.5, color=INK2, transform=ax.get_xaxis_transform())
# b: value after stimulation k at its shut-in, held until the next shut-in
xe = np.r_[0.0, [X_(hs, WIN[hs][1]) for hs in ORDER]]                  # 'pre' at the start of HS2
xstep = np.r_[xe, XMAX + 0.03]
for nm, (c, med, lo, hi) in PATH.items():
    bx.fill_between(xstep, np.r_[lo, lo[-1]], np.r_[hi, hi[-1]], step="post", color=c, alpha=0.13, lw=0)
    bx.step(xstep, np.r_[med, med[-1]], where="post", c=c, lw=1.1, label=nm); bx.plot(xe, med, "D", c=c, ms=2.6)
for nm, (c, med, lo, hi) in PATHS.items():                             # storativity: dashed
    bx.fill_between(xstep, np.r_[lo, lo[-1]], np.r_[hi, hi[-1]], step="post", color=c, alpha=0.07, lw=0)
    bx.step(xstep, np.r_[med, med[-1]], where="post", c=c, lw=1.0, ls=(0, (3, 1.5))); bx.plot(xe, med, "v", c=c, ms=2.6)
bx.axhline(0, color="0.75", lw=0.6, zorder=0)
XF = XMAX + 0.2                                                       # field post-stimulation estimates, right of the time axis
bx.plot(XF, fm, "D", c="k", mfc="white", mec="k", mew=0.9, ms=5, clip_on=False, zorder=6)
bx.plot(XF, fsm, "v", c="k", mfc="white", mec="k", mew=0.9, ms=5.5, clip_on=False, zorder=6)
bx.text(XF, fm - 0.035, f"{fm:+.2f}", fontsize=5.5, ha="center", va="top", clip_on=False); bx.text(XF, fsm - 0.035, f"{fsm:+.2f}", fontsize=5.5, ha="center", va="top", clip_on=False)
pass                                                                   # "field (post)" note removed
bx.set_ylabel("mean log change"); bx.set_ylim(B0, B1)   # zero aligned with the right (events) axis; bx.set_yticks([-0.2, 0, 0.2, 0.4, 0.6, 0.8])
from matplotlib.lines import Line2D as L_
h_ = [L_([], [], c=c, lw=1.1, marker="D", ms=2.6) for nm, (c, *_ ) in PATH.items()] + [L_([], [], c=c, lw=1.0, ls=(0, (3, 1.5)), marker="v", ms=2.6) for nm, (c, *_ ) in PATHS.items()] + [
      L_([], [], c=CF, lw=1.2, marker="o", mfc="white", mec=CF, ms=3.5), L_([], [], ls="", marker="D", mfc="white", mec="k", ms=4.5), L_([], [], ls="", marker="v", mfc="white", mec="k", ms=5)]
t_ = [f"Δlog D, {nm}" for nm in PATH] + [f"Δlog S$_{{app}}$, {nm}" for nm in PATHS] + [ "FBG residual strain (mean, range)", "field Δlog D", "field Δlog S$_{app}$"]
bx.legend(h_, t_, fontsize=5.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.19), ncol=3, columnspacing=0.8, handlelength=1.6, labelspacing=0.3)
for xp_, mk_, ms_ in ((-0.21, "D", 5), (-0.11, "v", 5.5)):               # pre-stimulation (initial) state: zero change
    bx.plot(xp_, 0, mk_, mfc="white", mec="k", mew=0.9, ms=ms_, clip_on=False, zorder=6)
bx.set_xlim(-0.28, XMAX + 0.34); bx.set_xticks(xt)     # room for the field markers inside the frame
bx.set_xticks([-0.16] + list(xt) + [XF]); bx.set_xticklabels(["pre\n(Jan 2017)"] + [hs for hs in ORDER] + ["post\n(Mar 2017)"], rotation=0, fontsize=6, linespacing=1.0); bx.tick_params(axis="x", pad=5)
bx.set_xlabel("stimulation (8–15 Feb 2017)", fontsize=6)
for a in (bx,):
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
    for sp in a.spines.values(): sp.set_color(SPC); sp.set_linewidth(0.8)
    tr = mtr.blended_transform_factory(a.transData, a.transAxes)
    for xb in []:                                                       # time-cut marks removed
        w = GAP*0.45
        a.add_patch(Rectangle((xb - w/2, -0.04), w, 0.08, transform=tr, fc="white", ec="none", clip_on=False, zorder=10))
        for dx_ in (-w/2, w/2): a.plot([xb + dx_ - 0.012, xb + dx_ + 0.012], [-0.06, 0.06], transform=tr, c=SPC, lw=0.9, clip_on=False, zorder=11)
for a, l in (): a.text(0.012, 1.0, l, transform=mtr.blended_transform_factory(fig.transFigure, a.transAxes), fontweight="bold", fontsize=9, va="top")
ax.spines["top"].set_visible(False); ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)
bx.spines["top"].set_visible(True); bx.spines["top"].set_color(SPC); bx.spines["top"].set_linewidth(0.8)
for sp in ax.spines.values(): sp.set_color(SPC); sp.set_linewidth(0.8)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf")
print("strain axis top", round(A1)); print("res range", round(RES.res.min()), round(RES.res.max())); print( "field mean D", round(fm, 3), "S", round(fsm, 3))
