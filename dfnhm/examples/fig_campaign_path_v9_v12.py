"""v9 vs v12 (7 Dec 2026, copy of fig_campaign_path_v9_v11.py, same layout). Earlier: v9 vs v11 vs v11-U(a) (7 Dec 2026, copy of fig_campaign_path_v7_v9Ub.py). Campaign time line: (a) cumulative located seismic events; (b) path through the six stimulations in mean dlog D over the usable
interval pairs (v7 catalogue clouds, v8a, v9 held-out, v9 control; median and 16-84 % over realisations; field: dashed, after HS1).
Same broken time axis as campaign_overview (each stimulation on its own clock time, time between stimulations cut at //).
The path value after stimulation k is drawn at the shut-in time of k and held (step) until the next stimulation.
usage (from dfnhm/examples): python3 fig_campaign_path_v9.py <hs_x root> <seismic catalogue csv> <out stem>"""
import sys, glob, re, pickle, warnings, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.transforms as mtr
from matplotlib.lines import Line2D as L_s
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
def load(tag, mode): return {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, "rb")) for f in glob.glob(f"out/concept_campaign/site{tag}_parts/{mode}_[0-9]*.pkl") if 27 <= int(re.findall(r"_(\d+)\.pkl", f)[0]) <= 50}   # realisations 27-50 for every model
U, fD = V.U, V.fD; fm = fD[U].mean()
ENS = ((("_v9_test", "patch"), BLU, "v9"), (("_v12_test", "patch"), "#d62728", "v12"))   # v9 and v12 (7 Dec)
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
fig, (ka, sa, bx) = plt.subplots(3, 1, figsize=(104.5/25.4, 117.97/25.4), sharex=True, gridspec_kw=dict(height_ratios=[0.3, 0.3, 1.12], hspace=0.12))
fa = fig.add_axes([0, 0, 0.001, 0.001]); fa.set_visible(False)   # panel c (strain) removed
fig.subplots_adjust(left=0.155, right=0.72, top=0.944, bottom=0.245)
ax = bx.twinx(); ax.set_zorder(bx.get_zorder() - 1); bx.patch.set_visible(False)   # third axis: seismicity (offset right)
vx = bx.twinx(); vx.set_zorder(bx.get_zorder() - 2)                                     # secondary axis: cumulative injected volume
ax.spines["right"].set_position(("axes", 1.2))
cat = pd.read_csv(CAT, parse_dates=["time_utc"]).dropna(subset=["MA"])
cat["dn"] = cat.time_utc.map(pd.Timestamp.toordinal).values + 366 + (cat.time_utc.dt.hour*3600 + cat.time_utc.dt.minute*60 + cat.time_utc.dt.second).values/86400.0
CV = "0.7"; V0 = 0.0   # light gray (7 Dec)
for hs in ORDER:                                                       # cumulative injected volume (whole test-day log), m3
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0]).iloc[::5]
    t = d.time_datenum.values; q = d.cleaned_flow_lpm.values; V = V0 + np.cumsum(np.clip(q, 0, None)*np.diff(t, prepend=t[0])*1440)/1000.0
    vx.plot(X_(hs, t), V, c=CV, lw=1.1, alpha=0.85); V0 = V[-1]
# ---- a: water vented back from the injection interval per stimulation (cleaned flow < -0.5 L/min), as % of the volume injected in that test
import h5py
CF = "#3b5f6b"; BF = []
for hs in ORDER:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0], usecols=["time_datenum", "cleaned_flow_lpm"])
    t = d.time_datenum.values; q = d.cleaned_flow_lpm.values; dt = np.diff(t, prepend=t[0])*1440
    vin = np.nansum(np.clip(q, 0, None)*dt); vv = np.nansum(np.where(q < -0.5, -q, 0)*dt)
    vp = 0.0                                                               # outflow from the opened PRP intervals (bucket volumes)
    for fb in glob.glob(f"{SRC}/{hs}/{hs}/Backflow/*PRP*.mat"):
        with h5py.File(fb, "r") as h:
            ks = []; h.visititems(lambda nm, o: ks.append(nm) if isinstance(o, h5py.Dataset) else None)
            vp += float(np.nansum(h[[k for k in ks if k.lower().endswith("volume")][0]][()]))
    BF.append((hs, vv, vp, vin)); xe_ = X_(hs, WIN[hs][1]) - 0.045
    sa.bar(X_(hs, (WIN[hs][0] + WIN[hs][1])/2), 100*vv/vin, width=0.6*(WIN[hs][1] - WIN[hs][0]), color=HSC[hs][0], ec="none", zorder=3)   # same colours as the stimulation events
    sa.text(X_(hs, (WIN[hs][0] + WIN[hs][1])/2), 100*vv/vin + 1.5, f"{vv:.0f} L", ha="center", va="bottom", fontsize=5.5, color=INK2)
sa.set_ylim(0, 42); sa.set_yticks([0, 20, 40]); sa.set_ylabel("vented\nback (%)")

for sp in sa.spines.values(): sp.set_visible(True); sp.set_color(SPC); sp.set_linewidth(0.8)
sa.tick_params(axis="x", length=0)
# ---- b: permeability of each stimulated interval before and after (own pulse-test refits, aperture_all_intervals.csv; 1 sigma)
AP = pd.read_csv("/home/claude/isc_in/src/data/aperture_all_intervals.csv", index_col=0); HSIV = pd.read_csv("/home/claude/isc_in/src/data/hs_injection_points.csv").set_index("hs")
for hs in ORDER:                                                       # log k of the stimulated interval, pre (open) and post (filled), vertically aligned
    iv = HSIV.loc[hs, "interval"]; r_ = AP.loc[iv]; xc = X_(hs, (WIN[hs][0] + WIN[hs][1])/2); c_ = HSC[hs][0]
    ka.annotate("", xy=(xc, r_.logk1), xytext=(xc, r_.logk0), arrowprops=dict(arrowstyle="-|>", color=c_, lw=1.1, shrinkA=3, shrinkB=3, mutation_scale=7))
    ka.errorbar(xc, r_.logk0, yerr=r_.se0, fmt="o", mfc="white", mec=c_, ecolor=c_, ms=4, mew=1.1, elinewidth=0.8, capsize=0, zorder=4)
    ka.errorbar(xc, r_.logk1, yerr=r_.se1, fmt="o", mfc=c_, mec=c_, ecolor=c_, ms=4, elinewidth=0.8, capsize=0, zorder=4)
    ka.text(xc + 0.03, (r_.logk0 + r_.logk1)/2, f"+{r_.dlogk:.1f}", fontsize=5.5, color=INK2, va="center", ha="left")
ka.set_ylim(-17.7, -12.7); ka.set_yticks([-17, -15, -13]); ka.set_ylabel("log k\n(m²)")
for sp in ka.spines.values(): sp.set_visible(True); sp.set_color(SPC); sp.set_linewidth(0.8)
ka.tick_params(axis="x", length=0)

# ---- c: peak FBG strain change during each stimulation (max |d strain| over all sensors, from indicators_vs_path.csv, pre-registered log rev 284)
IND = pd.read_csv("/home/claude/audited/figures_out/indicators_vs_path.csv", index_col=0)
for hs in ORDER:
    xc = X_(hs, (WIN[hs][0] + WIN[hs][1])/2); v = IND.loc[hs, "fbg_peak_max"]
    fa.bar(xc, v, width=0.6*(WIN[hs][1] - WIN[hs][0]), color=HSC[hs][0], ec="none", zorder=3)
    fa.text(xc, v + 15, f"{v:.0f}", ha="center", va="bottom", fontsize=5.5, color=INK2)
fa.set_ylim(0, 700); fa.set_yticks([0, 300, 600]); fa.set_ylabel("peak\nstrain (µε)")
for sp in fa.spines.values(): sp.set_visible(True); sp.set_color(SPC); sp.set_linewidth(0.8)
fa.tick_params(axis="x", length=0)
N0 = 0
for hs in ORDER:
    g = cat[cat.hs == hs].sort_values("dn"); x = X_(hs, g.dn.values); a_, b_ = WIN[hs]
    xs = np.r_[X_(hs, a_), x, X_(hs, b_)]; ns = np.r_[N0, N0 + np.arange(1, len(g) + 1), N0 + len(g)]
    ax.step(xs, ns, where="post", c=HSC[hs][0], lw=1.2, alpha=0.8); N0 += len(g)
    ax.text(X_(hs, b_), N0 + 80, f"+{len(g)}", ha="right", va="bottom", fontsize=5.2, color="#7a4b8c")
B1, A1, B0 = 0.8, 4650, -0.2;   # ylim min -0.2 (user, 7 Dec)
ax.set_ylim(A1*B0/B1, A1); VT = 8.5; vx.set_ylim(VT*B0/B1, VT); vx.set_yticks([0, 2, 4, 6, 8])
vx.set_ylabel("cumulative injected volume (m³)", color=CV); vx.tick_params(axis="y", colors=CV)
for k_ in ("top", "left", "bottom"): vx.spines[k_].set_visible(False)
vx.spines["right"].set_color(SPC); vx.spines["right"].set_linewidth(0.8)
ax.spines["right"].set_bounds(0, A1); ax.yaxis.set_label_coords(1.36, (-B0/(B1 - B0) + 1)/2); ax.set_yticks([0, 1000, 2000, 3000, 4000]); ax.set_ylabel("cumulative located events", color="#7a4b8c"); ax.tick_params(axis="y", colors="#7a4b8c")
for hs, xm in zip(ORDER, xt):
    continue                                                          # experiment labels now on the x axis
    ax.text(xm, 1.13, hs, ha="center", va="bottom", fontsize=6, fontweight="bold", transform=ax.get_xaxis_transform())
    ax.text(xm, 1.03, HSC[hs][1], ha="center", va="bottom", fontsize=5.5, color=INK2, transform=ax.get_xaxis_transform())
# b: value after stimulation k at its shut-in, held until the next shut-in
xe = np.r_[0.0, [X_(hs, WIN[hs][1]) for hs in ORDER]]                  # 'pre' at the start of HS2
xstep = np.r_[xe, XMAX + 0.03]
for nm, (c, med, lo, hi) in PATH.items():
    if nm == "v12": bx.fill_between(xstep, np.r_[lo, lo[-1]], np.r_[hi, hi[-1]], step="post", color=c, alpha=0.13, lw=0)   # band for v9 only (readability)
    bx.step(xstep, np.r_[med, med[-1]], where="post", c=c, lw=1.1, label=nm); bx.plot(xe, med, "D", c=c, ms=2.6)
for nm, (c, med, lo, hi) in PATHS.items():                             # storativity: dashed
    if nm == "v12": bx.fill_between(xstep, np.r_[lo, lo[-1]], np.r_[hi, hi[-1]], step="post", color=c, alpha=0.07, lw=0)
    bx.step(xstep, np.r_[med, med[-1]], where="post", c=c, lw=1.0, ls=(0, (3, 1.5))); bx.plot(xe, med, "v", c=c, ms=2.6)
bx.axhline(0, color="0.75", lw=0.6, zorder=0)
XF = XMAX + 0.3                                                       # field post-stimulation estimates, right of the time axis
bx.plot(XF, fm, "D", c="k", mfc="white", mec="k", mew=0.9, ms=5, clip_on=False, zorder=6)
bx.plot(XF, fsm, "v", c="k", mfc="white", mec="k", mew=0.9, ms=5.5, clip_on=False, zorder=6)
bx.text(XF, fm - 0.035, f"{fm:+.2f}", fontsize=5.5, ha="center", va="top", clip_on=False); bx.text(XF, fsm + 0.035, f"{fsm:+.2f}", fontsize=5.5, ha="center", va="bottom", clip_on=False)   # label above the marker (ylim -0.2)
pass                                                                   # "field (post)" note removed
bx.set_ylabel("mean log change"); bx.set_ylim(B0, B1)   # zero aligned with the right (events) axis; bx.set_yticks([-0.2, 0, 0.2, 0.4, 0.6, 0.8])
from matplotlib.lines import Line2D as L_
h_ = [L_([], [], c=c, lw=1.1, marker="D", ms=2.6) for nm, (c, *_ ) in PATH.items()] + [L_([], [], c=c, lw=1.0, ls=(0, (3, 1.5)), marker="v", ms=2.6) for nm, (c, *_ ) in PATHS.items()] + [
      L_([], [], ls="", marker="o", mfc="white", mec="0.4", ms=4), L_([], [], ls="", marker="o", mfc="0.4", mec="0.4", ms=4), L_([], [], ls="", marker="D", mfc="white", mec="k", ms=4.5), L_([], [], ls="", marker="v", mfc="white", mec="k", ms=5)]
t_ = [f"Δlog D, {nm}" for nm in PATH] + [f"Δlog S$_{{app}}$, {nm}" for nm in PATHS] + [ "interval k, pre (Jan 2017)", "interval k, post (Mar 2017)", "field Δlog D", "field Δlog S$_{app}$"]
bx.legend(h_, t_, fontsize=5.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3, columnspacing=0.8, handlelength=1.6, labelspacing=0.3)
for xp_, mk_, ms_ in ((-0.31, "D", 5), (-0.21, "v", 5.5)):               # pre-stimulation (initial) state: zero change
    bx.plot(xp_, 0, mk_, mfc="white", mec="k", mew=0.9, ms=ms_, clip_on=False, zorder=6)
bx.set_xlim(-0.38, XMAX + 0.44); bx.set_xticks(xt)     # room for the field markers inside the frame
bx.set_xticks([-0.26] + list(xt) + [XF]); bx.set_xticklabels(["pre\n(Jan 2017)"] + [hs for hs in ORDER] + ["post\n(Mar 2017)"], rotation=0, fontsize=6, linespacing=1.0); bx.tick_params(axis="x", pad=5)
bx.set_xlabel("stimulation (8–15 Feb 2017)", fontsize=6)
for a in (bx,):
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
    for sp in a.spines.values(): sp.set_color(SPC); sp.set_linewidth(0.8)
    tr = mtr.blended_transform_factory(a.transData, a.transAxes)
    for xb in []:                                                       # time-cut marks removed
        w = GAP*0.45
        a.add_patch(Rectangle((xb - w/2, -0.04), w, 0.08, transform=tr, fc="white", ec="none", clip_on=False, zorder=10))
        for dx_ in (-w/2, w/2): a.plot([xb + dx_ - 0.012, xb + dx_ + 0.012], [-0.06, 0.06], transform=tr, c=SPC, lw=0.9, clip_on=False, zorder=11)
for a, l in ((ka, "a."), (sa, "b."), (bx, "c.")): a.text(0.012, {bx: 1.0, sa: 1.12, ka: 1.12}[a], l, transform=mtr.blended_transform_factory(fig.transFigure, a.transAxes), fontweight="bold", fontsize=9, va="top")
ax.spines["top"].set_visible(False); ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)
bx.spines["top"].set_visible(True); bx.spines["top"].set_color(SPC); bx.spines["top"].set_linewidth(0.8)
for sp in ax.spines.values(): sp.set_color(SPC); sp.set_linewidth(0.8)
print("BF", [(h, round(v), round(p), round(i), round(100*(v + p)/i, 1)) for h, v, p, i in BF]); fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf")
print("B0", B0, "min band", round(min(np.nanmin(v[2]) for v in PATHS.values()), 2)); print("events", N0, "field mean D", round(fm, 3), "S", round(fsm, 3)); print({k: np.round(v[1], 3).tolist() for k, v in PATHS.items()}); print({k: np.round(v[1], 3).tolist() for k, v in PATH.items()})
