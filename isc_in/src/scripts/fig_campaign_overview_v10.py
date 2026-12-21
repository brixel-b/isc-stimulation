"""Campaign overview (Feb 2017, six hydraulic stimulations).
a. section map: interval pairs coloured by dlog S_app, interval rings by db, seismic events within +-3 m of the view plane; locator below
b. flow rate + cumulative injected volume   c. injection pressure + cross-hole monitoring pressures
d. seismicity (magnitude per event, cumulative count)   e. FBG strain change (all sensors, relative to the start of each test)
Time axis of b-e: each stimulation on its own clock time, the time between stimulations cut at //.
usage (from isc_in/src): python3 scripts/fig_campaign_overview_v10.py <hs_x root> <out stem>
v10 (15 Dec 2026): b zoomed on the interval volume (boreholes clipped at 24 m, tunnel at 20 m), shorter b title; c labels staggered, no overlaps; panel letters d-g in the left margin; v9: FULL PAGE (180 x 225 mm): row 1 a map + b repeat-test geometry (3D, orthographic), row 2 c test timeline, row 3 d-g time series at full width; v8: panel-c legend narrowed to fit the page; v7: interval names only above each column (distances in the caption), shorter legend in the right margin; v6: nearest-interval names on one line above each column, legend in the right margin (v5 labels hid the curves); v5: panel c: the two nearest monitoring intervals in one colour, others grey, no distance colour bar; their names and distances printed per stimulation; v4: shorter panel-d header, true minus signs; v3: v2 layout fixes (shorter annotations and legends, no overlaps); v2: (1) panel d: seismogenic index and seismic share of total deformation per stimulation (Villiger et al. 2020, Table 3.1)
above each column; event total moved to the cumulative axis label; (2) projection plane stated (best-fit plane of the INJ and PRP boreholes, dip and
dip direction printed); "pressure interval" legend clarified; (3) panel c: the two monitoring intervals nearest to each injection in colour, the rest grey."""
import matplotlib.patheffects as pe_
import sys, os, glob, numpy as np, pandas as pd, h5py, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.transforms as mtr
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D as L
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load; from fault_traces import traces
SRC, OUT = sys.argv[1], sys.argv[2]
INK, INK2 = "#222222", "#6b6b6b"; SPC = "#8a8a8a"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
HSC = {"HS4": ("#8073ac", "S3.1"), "HS5": ("#542788", "S3.2"), "HS1": ("#f1b6da", "S1.3"), "HS2": ("#de77ae", "S1.2"),
       "HS3": ("#c51b7d", "S1.1"), "HS8": ("#8e0152", "S1.0")}
# ------------------------------------------------------------------ geometry + map data (as figS_seismicity_hydraulics, dots, slab 3 m)
SLAB = 3.0
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
BH = ("INJ1", "INJ2", "PRP1", "PRP2", "PRP3")
P0 = np.vstack([v for k, v in bh.items() if k in BH]); c0 = P0.mean(0); _, _, Vt = np.linalg.svd(P0 - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
FT = traces(c0, Vt)
nrm = Vt[2]/np.linalg.norm(Vt[2]); nrm = -nrm if nrm[2] < 0 else nrm                      # upward normal of the view plane (x east, y north, z up)
DIP = float(np.degrees(np.arccos(nrm[2]))); DDIR = float(np.degrees(np.arctan2(nrm[0], nrm[1])) % 360)
print(f"view plane: dip {DIP:.0f} deg, dip direction {DDIR:.0f} deg")
cat = pd.read_csv("data/seismic_catalogue_viewer.csv", parse_dates=["time_utc"]).dropna(subset=["MA"]); X = cat[["x", "y", "z"]].values.astype(float)
pairs = pd.read_csv("data/cri_paired_D.csv"); pairs["dlogS"] = np.log10(pairs.S1/pairs.S0)
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); A["sig"] = A.dlogk.abs() >= 2*A.se_d
C_OPEN, C_CLOSE, C_NS = "#1b9e77", "#d95f02", "#9a9a9a"
SCM = LinearSegmentedColormap.from_list("dS", ["#0b3b7a", "#3a86d6", "#a9cdf0", "#ececec", "#e6b98a", "#b5782e", "#6b3d0f"]); snrm = TwoSlopeNorm(0, -1.0, 1.0)

H0, HX = 225.0, 0.0                                   # original layout height (mm) + headroom for the Switzerland map (mm)
VS = H0/(H0 + HX); vy = lambda y: y*VS            # map old vertical fractions into the taller figure
FIG_W, FIG_H = 180/25.4, (H0 + HX)/25.4
fig = plt.figure(figsize=(FIG_W, FIG_H))
LM, MW = 0.03, 0.315                                    # map column: left margin, width (figure fraction)
RX0, RX1 = 0.47, 0.925                                  # time-series column
fx = lambda mm: mm/180.0; fy = lambda mm: 1 - mm/H0           # mm from the left / from the top -> figure fraction
TOP, BOT = fy(133), fy(214)
RX0, RX1 = fx(24), fx(160)
ax = fig.add_axes([fx(6), fy(78), fx(64), 72/H0]); ax.set_anchor("C")
# ---- a. map
coll = np.array([v[0] for k, v in bh.items() if k in BH]).mean(0); polys = []
for t in tun:
    if np.min(np.linalg.norm(t["v"] - coll, axis=1)) > 12 or np.ptp(t["v"][:, 2]) > 10 and t["v"][:, 2].mean() > 40: continue
    p = pr(t["v"]); polys += [p[[a_, b_, c_]] for a_, b_, c_ in zip(t["i"], t["j"], t["k"])]
ax.add_collection(PolyCollection(polys, facecolor="#e4e4e4", edgecolor="none", zorder=0))
BHC = {"INJ": "#0a6cff", "PRP": "#e8202a", "FBS": "#00a99d"}   # borehole types (locator + legend); boreholes not drawn on the main map
LBL = []; E = pr(X); XL, YL = (-9.0, 11.0), (-21.5, 5.4)            # zoomed; HS1 near the bottom-left corner, locator in the top-left corner
keep = np.ones(len(X), bool); evh = []                   # all located events, projected onto the view plane
for hs in ("HS4", "HS5", "HS8", "HS1", "HS2", "HS3"):
    m = keep & (cat.hs.values == hs)
    ax.scatter(E[m, 0], E[m, 1], s=1.65, c=HSC[hs][0], alpha=.45, lw=0, zorder=1.3, rasterized=True)
    evh.append((L([], [], ls="", marker="o", ms=3.2, mfc=HSC[hs][0], mec="none"), f"{hs} ({HSC[hs][1]}): {m.sum()}"))
CS1, CS3 = "#e66101", "#2e8b3a"
from matplotlib.patches import Polygon as Poly
FTX = {"S3.2": 13.0, "S1.3": 4.3, "S1.1": 5.0, "S1.2": 6.0}                                                   # per-fault shift of the label from the right edge (m)
for z, Ls in FT.items():                                  # fault traces in the view plane
    c_ = CS1 if z.startswith("S1") else CS3
    for l in Ls:
        k = (l[:, 0] > XL[0]) & (l[:, 0] < XL[1]) & (l[:, 1] > YL[0]) & (l[:, 1] < YL[1])
        if k.sum() > 1: ax.plot(l[k, 0], l[k, 1], c=c_, lw=1.1, alpha=.9, ls=(0, (4, 2)), zorder=1.1)
        if k.sum() > 1:                                   # fault name, rotated along the trace, near its right end in the frame
            seg = l[k]; seg = seg[np.argsort(seg[:, 0])]; xr_ = min(seg[-1, 0], XL[1]) - FTX.get(z, 0.6)
            j = np.searchsorted(seg[:, 0], xr_).clip(1, len(seg) - 1); y_ = np.interp(xr_, seg[:, 0], seg[:, 1])
            d_ = seg[j] - seg[j - 1]; ang_ = np.degrees(np.arctan2(d_[1], d_[0]))
            ax.text(xr_, y_ + 0.45, z, rotation=ang_, rotation_mode="anchor", ha="right", va="bottom", fontsize=6.2, color=c_, zorder=4,
                    transform_rotates_text=True)
HSI = pd.read_csv("data/hs_injection_points.csv").set_index("hs"); HSI_ = HSI
C_MON, C_FBG = BHC["PRP"], BHC["FBS"]                         # projected monitoring points
mon = pr(M.loc[[i for i in M.index if i.startswith(("prp", "inj2"))], ["x", "y", "z"]].values.astype(float))   # PRP + INJ2 (passive borehole) intervals
for p_ in pk:                                                  # packed interval extent (top-bottom), projected; PRP + INJ2 only
    a3, b3 = p_["v"][-2], p_["v"][-1]; dd = np.linalg.norm(M.values.astype(float) - (a3 + b3)/2, axis=1); ivn = M.index[dd.argmin()]
    if ivn.startswith(("prp", "inj2")):
        if ivn.startswith("inj2"):                             # INJ2: fixed +-1 m about the interval centre, along the borehole
            c3 = (a3 + b3)/2; u3 = (b3 - a3)/np.linalg.norm(b3 - a3); a3, b3 = c3 - u3, c3 + u3
        e2 = pr(np.vstack([a3, b3])); ax.plot(e2[:, 0], e2[:, 1], c=C_MON, lw=0.9, alpha=0.45, solid_capstyle="butt", zorder=1.19)
ax.scatter(mon[:, 0], mon[:, 1], marker="s", s=27.4, c=C_MON, edgecolor="black", lw=0.5, zorder=1.21)
for b in (1, 2, 3):
    with h5py.File(f"{SRC}/HS4/HS4/FBG_strain_data/FBG_FBS{b}_strain_all_experiments.mat", "r") as h: DD_ = h[f"DD{b}"][:, 0]
    P_ = bh[f"FBS{b}"]; sb_ = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P_, axis=0), axis=1))]
    fq = pr(np.array([[np.interp(d, sb_, P_[:, k]) for k in range(3)] for d in DD_]))
    ax.scatter(fq[:, 0], fq[:, 1], marker="^", s=27.4, c=C_FBG, edgecolor="white", lw=0.5, zorder=1.2)
LOFF = {}                      # default: label to the right of the point
def xpoly(P, Q):                                              # first intersection of two 2D polylines
    for i in range(len(P) - 1):
        for j in range(len(Q) - 1):
            a1, a2, b1, b2 = P[i], P[i + 1], Q[j], Q[j + 1]; d = (a2 - a1)[0]*(b2 - b1)[1] - (a2 - a1)[1]*(b2 - b1)[0]
            if abs(d) < 1e-12: continue
            t = ((b1 - a1)[0]*(b2 - b1)[1] - (b1 - a1)[1]*(b2 - b1)[0])/d; u = ((b1 - a1)[0]*(a2 - a1)[1] - (b1 - a1)[1]*(a2 - a1)[0])/d
            if 0 <= t <= 1 and 0 <= u <= 1: return a1 + t*(a2 - a1)
    return None
SNAP = {"HS5": ("INJ1", "S3.2"), "HS3": ("INJ1", "S1.1"), "HS2": ("INJ1", "S1.2"), "HS1": ("INJ2", "S1.3")}   # drawn where the borehole crosses its fault trace
for hs, r in HSI.iterrows():
    p = pr(r[["x", "y", "z"]].values.astype(float))[0]; c_ = CS1 if r.zone.startswith("S1") else CS3
    if hs in SNAP:
        q = xpoly(pr(bh[SNAP[hs][0]]), FT[SNAP[hs][1]][0])
        if q is not None: print(f"{hs}: drawn on {SNAP[hs][1]} along {SNAP[hs][0]}, shifted {np.linalg.norm(q - p):.2f} m in the view plane"); p = q
    ax.scatter(*p, marker="*", s=98, facecolor=BHC["INJ"], edgecolor="none", zorder=5, path_effects=[pe_.Stroke(linewidth=2.6, foreground="white"), pe_.Normal()])
    dx_, ha_ = LOFF.get(hs, (1.1, "left"))
    ax.text(p[0] + dx_, p[1], hs, ha=ha_, va="center", fontsize=6.3, fontweight="bold", color=INK, zorder=6)
ax.set_aspect("equal"); ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([]); ax.set_yticks([])
ax.plot([XL[1] - 6, XL[1] - 1], [YL[0] + 1.2, YL[0] + 1.2], c="k", lw=1.0); ax.text(XL[1] - 3.5, YL[0] + 1.6, "5 m", ha="center", va="bottom", fontsize=6)
fig.text(0.008, fy(3.5), "a.", fontweight="bold", fontsize=9, va="top")
# event legend + pair colour bar under the map
fig.legend([L([], [], c=BHC["INJ"], lw=1.2), L([], [], c=BHC["PRP"], lw=1.2), L([], [], c=BHC["FBS"], lw=1.2),
            L([], [], ls="", marker="*", ms=7, mfc=BHC["INJ"], mec="none", path_effects=[pe_.Stroke(linewidth=2.0, foreground="white"), pe_.Normal()]),
            L([], [], c=CS1, lw=1.1, alpha=.9, ls=(0, (4, 2))), L([], [], c=CS3, lw=1.1, alpha=.9, ls=(0, (4, 2))),
            (L([], [], c=C_MON, lw=0.9, alpha=0.45), L([], [], ls="", marker="s", ms=4.9, mfc=C_MON, mec="black", mew=0.5)), L([], [], ls="", marker="^", ms=4.9, mfc=C_FBG, mec="white", mew=0.5)],
           ["INJ boreholes", "PRP boreholes", "FBS boreholes (FBG)", "stimulated interval", "S1 fault traces", "S3 fault traces",
            "monitoring interval (PRP, INJ2)", "FBG strain sensor"],
           loc="upper left", bbox_to_anchor=(fx(4), fy(80)), fontsize=5.6, frameon=False, ncol=2, columnspacing=0.8, handlelength=1.6,
           handletextpad=0.4, labelspacing=0.3, borderaxespad=0)
fig.legend([h for h, _ in evh], [t for _, t in evh], loc="upper left", bbox_to_anchor=(fx(4), fy(93.5)), fontsize=5.6, frameon=False, ncol=3,
           columnspacing=0.8, handletextpad=0.1, title=f"all located events, projected onto the best-fit\nplane of the INJ and PRP boreholes (dip {DIP:.0f}°, dip\ndirection {DDIR:03.0f}°)", title_fontsize=5.8, labelspacing=0.25, borderaxespad=0)
# ---- locator
axo = ax.inset_axes([0.0, 0.715, 0.354, 0.285]); axo.set_anchor("NW"); axo.set_facecolor("white"); axo.set_zorder(10)
allp = []
for t in tun:
    p = pr(t["v"]); allp += [p[[a, b, cc]] for a, b, cc in zip(t["i"], t["j"], t["k"])]
axo.add_collection(PolyCollection(allp, facecolor="#d9d9d9", edgecolor="none", zorder=0))
for k, v in bh.items():
    if k == "SBH1": continue
    p = pr(v); axo.plot(p[:, 0], p[:, 1], c=BHC.get(k[:3], "#c8c8c8"), lw=0.8 if k[:3] in BHC else 0.45, zorder=2)
axo.add_patch(Rectangle((XL[0], YL[0]), XL[1] - XL[0], YL[1] - YL[0], fill=False, ec="k", lw=0.8, zorder=3))
axo.plot([9, 29], [17, 17], c="k", lw=0.9); axo.text(19, 17.5, "20 m", ha="center", va="bottom", fontsize=5)
for hs, r in HSI_.iterrows():                               # stimulation points on the locator
    p = pr(r[["x", "y", "z"]].values.astype(float))[0]; axo.scatter(*p, marker="*", s=9, facecolor=BHC["INJ"], edgecolor="none", zorder=13, path_effects=[pe_.Stroke(linewidth=1.2, foreground="white"), pe_.Normal()])
axo.set_aspect("equal"); axo.set_xlim(-38.5, 33.5); axo.set_ylim(-38.5, 26.5); axo.set_xticks([]); axo.set_yticks([])
nv = np.array([0., 1., 0.]); dn_ = np.array([nv @ Vt[1], -(nv @ Vt[0])]); dn_ /= np.linalg.norm(dn_)
R = np.array([[dn_[1], dn_[0]], [-dn_[0], dn_[1]]]); rot = lambda pts: (R @ np.array(pts).T).T
NC, NS = np.array([-22.0, 15.0]), 6.0                    # north arrow centre and size, in locator data units (m)
tf = lambda pts: NC + NS*rot(pts)
axo.add_patch(plt.Polygon(tf([(0, 1), (-0.38, -0.65), (0, -0.3)]), closed=True, fc="k", ec="k", lw=0.6, zorder=12))
axo.add_patch(plt.Polygon(tf([(0, 1), (0.38, -0.65), (0, -0.3)]), closed=True, fc="w", ec="k", lw=0.6, zorder=12))
tx, ty = NC + NS*2.2*dn_; axo.text(tx, ty, "N", ha="center", va="center", fontsize=7.5, fontweight="bold", zorder=12)
print("north dir on map", dn_.round(2))

# ------------------------------------------------------------------ time series
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; GAP = 0.07
INJ, WIN = {}, {}
for hs in ORDER:
    f = glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0]; d = pd.read_csv(f).iloc[::5]
    INJ[hs] = (d.time_datenum.values, d.cleaned_flow_lpm.values, d.Injection_Pressure_MPa.values); WIN[hs] = (d.time_datenum.values[0], d.time_datenum.values[-1])
OFF, x0, breaks, xt = {}, 0.0, [], []
for hs in ORDER:
    a_, b_ = WIN[hs]; OFF[hs] = x0 - a_; xt.append(x0 + (b_ - a_)/2); x0 += (b_ - a_) + GAP; breaks.append(x0 - GAP/2)
breaks = breaks[:-1]; XMAX = x0 - GAP
def X_(hs, t): return t + OFF[hs]
def dnum(ts):  # pandas Timestamp -> matlab datenum (same clock as the injection logs)
    return ts.map(pd.Timestamp.toordinal).values + 366 + (ts.dt.hour.values*3600 + ts.dt.minute.values*60 + ts.dt.second.values)/86400.0
n = 4; hgt = (TOP - BOT); hp = 3.2/H0
H_ = (hgt - (n - 1)*hp)/n
axs = [fig.add_axes([RX0, TOP - (i + 1)*H_ - i*hp, RX1 - RX0, H_]) for i in range(n)]
for a in axs[1:]: a.sharex(axs[0])
bx, cx, dx, ex = axs
CQ, CV, CP, CM = "#1f4e9c", "#ff7f0e", "#c0392b", "#0e7c86"
# b. flow + volume
bv = bx.twinx(); V0 = 0.0
for hs in ORDER:
    t, q, p = INJ[hs]; dtd = np.diff(t, prepend=t[0]); V = V0 + np.cumsum(np.clip(q, 0, None)*dtd*1440)/1000.0
    bx.plot(X_(hs, t), q, c=CQ, lw=0.5); bv.plot(X_(hs, t), V, c=CV, lw=1.2)
    bv.text(X_(hs, t[-1]), V[-1] + 0.35, f"{V[-1] - V0:.2f} m³", ha="right", va="bottom", fontsize=5.6, color=INK, zorder=5, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.4))   # volume of this stimulation
    V0 = V[-1]
bx.set_ylim(-1, 38); bx.set_yticks([0, 15, 30]); bv.set_ylim(0, 10); bv.set_yticks([0, 4, 8])
bx.set_ylabel("flow rate\n(L/min)", color=CQ); bx.tick_params(axis="y", colors=CQ)
bv.set_ylabel("cum. volume\n(m³)", color=CV); bv.tick_params(axis="y", colors=CV)
bv.text(0.008, 0.97, f"total injected {V0:.1f} m³", transform=bv.transAxes, ha="left", va="top", fontsize=6, color=CV)
for hs, xm in zip(ORDER, xt): bx.text(xm, 1.04, hs, ha="center", va="bottom", fontsize=6.5, fontweight="bold", transform=bx.get_xaxis_transform())
from matplotlib.colors import LogNorm
HSI = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
DCM = plt.get_cmap("viridis"); DN = LogNorm(3, 30)                 # distance colour scale, panel e (log, 3-30 m)
from matplotlib.colors import ListedColormap
PCM = ListedColormap(plt.get_cmap("GnBu_r")(np.linspace(0.0, 0.8, 256)))   # panel c: own scale (dark blue near -> light green far)
PRPK = ("PRP1_1", "PRP1_2", "PRP1_3", "PRP2_1", "PRP2_2", "PRP3_1", "PRP3_2")
PD = np.array([np.linalg.norm(M.loc[k.lower().replace("_", "p"), ["x", "y", "z"]].values.astype(float) - HSI.loc[hs, ["x", "y", "z"]].values.astype(float))
               for hs in ORDER for k in PRPK])
PN = LogNorm(PD.min(), PD.max()); PTICK = (6, 10, 15, 25); print("PRP-injection distance range", PD.min().round(1), PD.max().round(1))
# c. pressure change dP = p - p(t0), t0 = start of each test (baseline: median of the first 2 min), symlog axis;
#    monitoring intervals coloured by 3D distance from the interval midpoint to that test's injection interval
#    (PRPb_i is read as interval prpbpi; passive INJ: see distance proxy below)
DPMIN = 0.004; C_GREY = "#c4c4c4"; C_NEAR = "#1f5aa6"; NEARLAB = {}
NM_ = lambda k: k[:4].upper() + "-" + k[-1]
def dP(x, n0):
    return np.clip(x - np.nanmedian(x[:n0]), DPMIN, None)
DPLOG = []
for hs in ORDER:
    f = glob.glob(f"{SRC}/{hs}/{hs}/Pressure_monitoring/*.mat")[0]; a_, b_ = WIN[hs]
    with h5py.File(f, "r") as h:
        tt = h["Data/Datenum"][0]; m = (tt >= a_) & (tt <= b_); idx = np.where(m)[0]
        n0 = max(1, int(np.sum(tt[idx] < tt[idx[0]] + 120/86400)))
        xi = HSI.loc[hs, ["x", "y", "z"]].values.astype(float); rows = []
        for k in PRPK:
            iv = k.lower().replace("_", "p"); rows.append((np.linalg.norm(M.loc[iv, ["x", "y", "z"]].values.astype(float) - xi), k))
        pas = "inj2" if HSI.loc[hs, "interval"].startswith("inj1") else "inj1"
        dpas = min(np.linalg.norm(M.loc[iv, ["x", "y", "z"]].values.astype(float) - xi) for iv in M.index if iv.startswith(pas))
        near2 = sorted([d for d, _ in rows] + [dpas])[:2]                          # the two monitoring intervals nearest to this injection
        NEARLAB[hs] = "\n".join(f"{(NM_(k.lower().replace('_', 'p')) if k != 'pas' else pas.upper() + '*')} {d:.1f} m" for d, k in sorted(rows + [(dpas, 'pas')])[:2])
        for dd_, k in sorted(rows, reverse=True):                   # far first, near on top
            yr = h["Data/" + k][0][idx]/1000.0; yr = (yr - np.nanmedian(yr[:n0]))[::10]; DPLOG.append((hs, k, np.nanmin(yr), np.nanmax(yr))); y = np.clip(yr, DPMIN, None)
            hi_ = dd_ <= near2[-1]
            cx.plot(X_(hs, tt[idx][::10]), y, c=C_NEAR if hi_ else C_GREY, lw=0.9 if hi_ else 0.45, alpha=0.95 if hi_ else 0.6, zorder=(3.5 if hi_ else 1.6))
        ti = h["time_inj"][0]; po = h["pressure_obs"][0]; k_ = np.where((ti >= a_) & (ti <= b_))[0]
        n0i = max(1, int(np.sum(ti[k_] < ti[k_[0]] + 120/86400)))
        # passive-INJ interval: exact interval not given in the files -> distance proxy = nearest interval midpoint of the passive borehole
        hi_ = dpas <= near2[-1]
        cx.plot(X_(hs, ti[k_][::5]), dP(po[k_], n0i)[::5], c=C_NEAR if hi_ else C_GREY, lw=0.9 if hi_ else 0.45, alpha=0.95 if hi_ else 0.6, zorder=(3.5 if hi_ else 1.6))
    t, q, p = INJ[hs]; n0p = max(1, int(np.sum(t < t[0] + 120/86400)))
    cx.plot(X_(hs, t), dP(p, n0p), c=CP, lw=0.6, alpha=0.55, zorder=3)
cx.set_yscale("log"); cx.set_ylim(DPMIN, 15)                     # log axis: dP <= DPMIN (incl. drops below baseline) sits on the bottom axis
cx.set_yticks([0.01, 0.1, 1, 10]); cx.set_yticklabels(["0.01", "0.1", "1", "10"])
cx.set_ylabel("Δp\n(MPa)")
D_ = pd.DataFrame(DPLOG, columns=["hs", "k", "min", "max"]); print("dP PRP min/max (MPa):", D_["min"].min().round(3), D_["max"].max().round(2))
cx.legend([L([], [], c=CP, lw=1.0, alpha=0.55), L([], [], c=C_NEAR, lw=0.9), L([], [], c=C_GREY, lw=0.6)],
          ["injection", "2 nearest\nmonitoring", "other\nmonitoring"], fontsize=5.0, frameon=False,
          loc="upper left", bbox_to_anchor=(1.004, 1.0), ncol=1, handlelength=0.8, handletextpad=0.3, columnspacing=0.8, borderaxespad=0)
# d. seismicity
cat["dn"] = dnum(cat.time_utc); dc = dx.twinx(); N0 = 0
for hs in ORDER:
    g = cat[cat.hs == hs].sort_values("dn"); x = X_(hs, g.dn.values)
    dx.scatter(x, g.MA, s=2.0, c=HSC[hs][0], lw=0, alpha=.7, rasterized=True)
    a_, b_ = WIN[hs]; xs = np.r_[X_(hs, a_), x, X_(hs, b_)]; ns = np.r_[N0, N0 + np.arange(1, len(g) + 1), N0 + len(g)]
    dc.step(xs, ns, where="post", c=INK, lw=0.9); N0 += len(g)
dx.set_ylim(-5.7, -1.55); dx.set_yticks([-5, -4, -3]); dx.set_ylabel("magnitude\n($M_A$)")
SI_ = dict(HS2=-5.8, HS4=-3.0, HS5=-2.4, HS3=-7.6, HS8=-4.9, HS1=-6.6); SH_ = dict(HS2="0.15 %", HS4="0.77 %", HS5="n/a", HS3="0.13 %", HS8="0.37 %", HS1="1.8 %")   # Villiger et al. 2020, Table 3.1
for hs, xm in zip(ORDER, xt):
    dx.text(xm, 0.985, f"Σ {SI_[hs]:.1f}\n{SH_[hs]}".replace("-", "\u2212"), transform=dx.get_xaxis_transform(), ha="center", va="top", fontsize=5.4, color=INK, linespacing=1.0,
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.3), zorder=6)
dx.text(-0.005, 1.0, f"{N0} located events · Σ seismogenic index · % seismic share of deformation (Villiger et al. 2020)", transform=dx.transAxes, ha="left", va="bottom", fontsize=5.4, color=INK2)
dc.set_ylim(0, 6200); dc.set_yticks([0, 2000, 4000]); dc.set_ylabel("cum. events", color=INK)
# e. FBG strain change (relative to the start of each test), all sensors; 30 s running median against spikes.
#    colour = 3D distance from each FBG sensor (along-hole depth -> position on the FBS trajectory) to that test's injection interval
for b in (1, 2, 3):
    with h5py.File(f"{SRC}/HS4/HS4/FBG_strain_data/FBG_FBS{b}_strain_all_experiments.mat", "r") as h:
        tt = h["time"][:, 0]; S = h[f"STRAIN{b}"][:]; DD = h[f"DD{b}"][:, 0]
    P = bh[f"FBS{b}"]; sb = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    XS = np.array([[np.interp(d, sb, P[:, k]) for k in range(3)] for d in DD])
    for hs in ORDER:
        a_, b_ = WIN[hs]; m = (tt >= a_) & (tt <= b_)
        sm = pd.DataFrame(S[m]).rolling(31, center=True, min_periods=1).median().values[::10]; sm = sm - sm[0]
        dist = np.linalg.norm(XS - HSI.loc[hs, ["x", "y", "z"]].values.astype(float), axis=1)
        for j in np.argsort(-dist):                                  # far sensors first, near ones on top
            ex.plot(X_(hs, tt[m][::10]), sm[:, j], c=DCM(DN(dist[j])), lw=0.45, alpha=0.9, zorder=2 + (30 - np.clip(dist[j], 3, 30))/30)
ex.axhline(0, c="#8a8a8a", lw=0.6, zorder=1.5); ex.set_ylim(-450, 450); ex.set_yticks([-400, 0, 400]); ex.set_ylabel("FBG strain\nchange (µε)")
def side_cbar(axp, cmap, norm, label, ticks=(3, 10, 30), ext="max"):
    pp = axp.get_position(); cax_ = fig.add_axes([pp.x1 + 0.012, pp.y0 + 0.08*pp.height, 0.007, 0.84*pp.height])
    cb_ = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax_, extend=ext); cb_.set_ticks(list(ticks)); cb_.set_ticklabels([f"{t:g}" for t in ticks])
    cb_.ax.minorticks_off(); cb_.ax.tick_params(labelsize=6, length=2, width=0.6, pad=1); cb_.outline.set_linewidth(0.6)
    cb_.set_label(label, fontsize=6.5, labelpad=2)
for hs, xm in zip(ORDER, xt):
    cx.text(xm, 1.01, ", ".join(l.rsplit(" ", 2)[0] for l in NEARLAB[hs].split("\n")), transform=cx.get_xaxis_transform(), ha="center", va="bottom", fontsize=4.6, color=C_NEAR, zorder=8)
side_cbar(ex, DCM, DN, "sensor distance\nto injection (m)")
# axes cosmetics, axis breaks, labels
for a in (bx, cx, dx, ex, bv, dc):
    a.spines["top"].set_visible(False)
for a in (bx, cx, dx, ex): a.spines["right"].set_visible(False)
for a in (bv, dc): a.spines["left"].set_visible(False); a.spines["bottom"].set_visible(False); a.spines["right"].set_visible(True)
for a in (bx, cx, dx): plt.setp(a.get_xticklabels(), visible=False)
bx.spines["top"].set_visible(True); bv.spines["top"].set_visible(True)                 # panel b framed on top
ex.set_xlim(-0.03, XMAX + 0.03); ex.set_xticks(xt); ex.set_xticklabels([pd.to_datetime(WIN[hs][0] - 719529, unit="D").strftime("%d Feb") for hs in ORDER])
ex.set_xlabel("stimulation date (2017); time between stimulations (overnight, weekend) cut at //", fontsize=6.5)
for a in axs:
    tr = mtr.blended_transform_factory(a.transData, a.transAxes)
    for xb in breaks:
        w = GAP*0.45
        a.add_patch(Rectangle((xb - w/2, -0.04), w, 0.08, transform=tr, fc="white", ec="none", clip_on=False, zorder=10))
        for dx_ in (-w/2, w/2): a.plot([xb + dx_ - 0.012, xb + dx_ + 0.012], [-0.06, 0.06], transform=tr, c=SPC, lw=0.9, clip_on=False, zorder=11)
for a, l in zip(axs, "defg"): a.text(fx(4), 1.0, l + ".", transform=mtr.blended_transform_factory(fig.transFigure, a.transAxes), fontweight="bold", fontsize=9, va="top")
fig.align_ylabels(axs)
for a in (ax, axo): 
    for sp in a.spines.values(): sp.set_visible(True); sp.set_linewidth(0.9); sp.set_color(SPC)
for a in fig.axes:
    for sp in a.spines.values(): sp.set_linewidth(0.9); sp.set_color(SPC)
# ---- Switzerland locator: inset in the top-right corner of panel a (left/bottom spines; east of ~Ticino cut by the frame)
import json
CH = [np.array(r) for r in json.load(open("data/switzerland_outline.json"))["rings"]]
kx = np.cos(np.radians(46.8)); fig.canvas.draw(); bb = ax.get_position()
LON0, LON1, LAT0, LAT1 = 5.85, 10.6, 45.76, 47.86                     # east edge ~ Ticino; full N-S extent
FW = 0.95*0.8*0.9*0.95*0.25*(10.6 - 5.85)/(9.15 - 5.85); wi = FW*bb.width*FIG_W; hi = wi*(LAT1 - LAT0)/((LON1 - LON0)*kx)   # true proportions
FH = hi/(bb.height*FIG_H); FR = (1 - FW - 0.04, 1 - FH - 0.03, FW, FH)   # nudged left and down from the corner               # inset frame in panel-a axes fractions
sx = ax.inset_axes(list(FR)); sx.set_zorder(11); sx.set_facecolor("none")
for r in CH: sx.fill(r[:, 0], r[:, 1], fc="#d0d0d0", ec="#d0d0d0", lw=0.5)
GTS = (8.3337, 46.5856)                                               # Grimsel Test Site (lon, lat), approx.
sx.scatter(*GTS, marker="*", s=40, c="k", edgecolor="none", zorder=5)
sx.text(GTS[0], GTS[1] + 0.1, "GTS", fontsize=6.2, fontproperties=__import__("matplotlib.font_manager", fromlist=["x"]).FontProperties(fname="/usr/share/fonts/truetype/google-fonts/ofl/anton/Anton-Regular.ttf", size=6.2), ha="center", va="bottom", color="k", zorder=6)
from matplotlib.patches import ConnectionPatch
for yb_, rad_ in ((1.0, 0.12), (0.0, 0.2)):                        # curved links: GTS star -> top-right / bottom-right corners of the site locator
    fig.add_artist(ConnectionPatch(xyA=GTS, coordsA=sx.transData, xyB=(1.0, yb_), coordsB=axo.transAxes, color="#8a8a8a", lw=0.6,
                                   connectionstyle=f"arc3,rad={rad_}", shrinkA=3, shrinkB=0, zorder=12))
sx.set_xlim(LON0, LON1); sx.set_ylim(LAT0, LAT1); sx.set_xticks([]); sx.set_yticks([])
sx.axis("off")

# ------------------------------------------------------------------ b. repeat (pre/post) cross-hole test geometry (3D, orthographic)
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
FL3 = pd.read_csv("/home/claude/audited/dfnhm/examples/out/fld3/pairs.csv"); PAIR = pd.read_csv("data/cri_paired_D_v12.csv") if os.path.exists("data/cri_paired_D_v12.csv") else pd.read_csv("/home/claude/audited/data/cri_paired_D_v12.csv")
SRC_REP = sorted(FL3.source.unique()); SRC_D = sorted(PAIR.source.unique()); RCV = sorted(set(FL3.obs))
gx = fig.add_axes([fx(76), fy(104), fx(100), 101/H0], projection="3d", proj_type="ortho"); gx.set_facecolor("none")
P_ = lambda k: M.loc[k, ["x", "y", "z"]].values.astype(float)
segs = [np.vstack([P_(a_), P_(b_)]) for a_, b_ in zip(FL3.source, FL3.obs) if a_ in M.index and b_ in M.index]
gx.add_collection3d(Line3DCollection(segs, colors="#9a9a9a", linewidths=0.35, alpha=0.35))
ctr = np.vstack([v for k, v in bh.items() if k in BH]).mean(0)
tri = []
for t in tun:
    if np.min(np.linalg.norm(t["v"] - ctr, axis=1)) > 20: continue
    tri += [t["v"][[a_, b_, c_]] for a_, b_, c_ in zip(t["i"], t["j"], t["k"])]
gx.add_collection3d(Poly3DCollection(tri, facecolor="#dedede", edgecolor="none", alpha=0.35))
RC_ = np.array([P_(k) for k in RCV if k in M.index]).mean(0)
for k, v in bh.items():
    if k[:3] not in BHC: continue
    kk = np.linalg.norm(v - RC_, axis=1) <= 24
    if kk.sum() < 2: continue
    w = v[kk]; gx.plot(w[:, 0], w[:, 1], w[:, 2], c=BHC[k[:3]], lw=0.9 if k[:3] != "FBS" else 0.6, alpha=0.9)
    gx.text(*w[-1], " " + k, fontsize=5.2, color=BHC[k[:3]], zorder=10)
R_ = np.array([P_(k) for k in RCV if k in M.index]); gx.scatter(R_[:, 0], R_[:, 1], R_[:, 2], s=6, c="white", edgecolor="#444444", lw=0.5, depthshade=False)
for k in SRC_REP:
    p_ = P_(k); dflt = k in SRC_D
    gx.scatter(*p_, marker="o", s=26, c=CQ if dflt else "white", edgecolor=CQ, lw=0.9, depthshade=False, zorder=12)
nrm2 = Vt[2]/np.linalg.norm(Vt[2]); az_ = np.degrees(np.arctan2(nrm2[1], nrm2[0])); el_ = np.degrees(np.arcsin(abs(nrm2[2])))
gx.view_init(elev=el_ + 12, azim=az_ + 28)
lim = R_; cc_ = lim.mean(0); hw = 0.62*np.ptp(lim, axis=0).max()
gx.set_xlim(cc_[0] - hw, cc_[0] + hw); gx.set_ylim(cc_[1] - hw, cc_[1] + hw); gx.set_zlim(cc_[2] - hw, cc_[2] + hw); gx.set_box_aspect((1, 1, 1)); gx.set_axis_off()
fig.text(fx(76), fy(3.5), "b.", fontweight="bold", fontsize=9, va="top")
fig.text(fx(82), fy(3.5), f"Repeat (pre/post) cross-hole tests:\n{len(SRC_REP)} sources × {len(RCV) - 1} receivers = {len(FL3)} pairs", fontsize=6.4, va="top")
fig.legend([L([], [], ls="", marker="o", ms=4.6, mfc=CQ, mec=CQ), L([], [], ls="", marker="o", ms=4.6, mfc="white", mec=CQ), L([], [], ls="", marker="o", ms=2.8, mfc="white", mec="#444444"), L([], [], c="#9a9a9a", lw=0.8, alpha=0.6)],
           [f"source, repeated; derivative analysis ({len(SRC_D)})", f"source, repeated; coupling only ({len(SRC_REP) - len(SRC_D)})", "receiver interval", "source–receiver path"],
           loc="lower left", bbox_to_anchor=(fx(82), fy(104)), fontsize=5.6, frameon=False, ncol=2, handletextpad=0.4, columnspacing=1.0)
# ------------------------------------------------------------------ c. timeline of the campaign
import matplotlib.dates as mdt
tl = fig.add_axes([RX0, fy(124), RX1 - RX0, 9/H0]); D_ = lambda s_: mdt.date2num(pd.Timestamp(s_))
tl.add_patch(Rectangle((D_("2017-01-09"), 0.25), D_("2017-01-21") - D_("2017-01-09"), 0.5, fc="#cfdcef", ec=CQ, lw=0.7))
tl.add_patch(Rectangle((D_("2017-03-06"), 0.25), D_("2017-03-17") - D_("2017-03-06"), 0.5, fc="#cfdcef", ec=CQ, lw=0.7))
tl.text(D_("2017-01-15"), 0.5, "pre-stimulation\ntests 9–20 Jan", ha="center", va="center", fontsize=5.6, color=INK)
tl.text(D_("2017-03-11.5") if False else D_("2017-03-11") + 0.5, 0.5, "post-stimulation\ntests 6–16 Mar", ha="center", va="center", fontsize=5.6, color=INK)
for hs in ORDER:
    d_ = mdt.date2num(pd.to_datetime(WIN[hs][0] - 719529, unit="D")); c_ = CS1 if HSI.loc[hs, "zone"].startswith("S1") else CS3
    tl.plot([d_, d_], [0.2, 0.8], c=c_, lw=1.6); tl.text(d_, 0.88 + 0.32*(ORDER.index(hs) % 2), hs, ha="center", va="bottom", fontsize=4.8, color=c_, fontweight="bold")
tl.annotate("", xy=(D_("2017-03-06"), 0.12), xytext=(D_("2017-02-15") + 0.6, 0.12), arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.6))
tl.text((D_("2017-03-06") + D_("2017-02-15"))/2, 0.2, "19 days", ha="center", va="bottom", fontsize=5.4, color=INK2)
tl.text(D_("2017-02-16") + 0.8, 0.5, "six stimulations\n8–15 Feb\n(S1 orange, S3 green)", ha="left", va="center", fontsize=5.4, color=INK)
tl.set_xlim(D_("2017-01-05"), D_("2017-03-20")); tl.set_ylim(0, 1); tl.set_yticks([])
tl.xaxis.set_major_locator(mdt.MonthLocator()); tl.xaxis.set_major_formatter(mdt.DateFormatter("1 %b 2017")); tl.xaxis.set_minor_locator(mdt.WeekdayLocator(byweekday=0))
for sp in ("top", "right", "left"): tl.spines[sp].set_visible(False)
tl.tick_params(axis="x", labelsize=6)
fig.text(fx(4), fy(116.5), "c.", fontweight="bold", fontsize=9, va="top")

fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf", dpi=300)
print("V", round(V0, 2), "events", N0)
