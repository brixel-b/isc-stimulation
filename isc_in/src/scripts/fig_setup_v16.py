"""Fig. 2 (draft v16, 15 Dec 2026; v16: panel a centred on the section window and scaled to fit its column (the true-scale face-on view, ~95 mm wide, does not fit beside a square 88.5 mm panel b in 180 mm); panel b keeps 2.81 mm per m; v15: panel a rolled so the section edges are near-horizontal/vertical on the page (fits beside b at true scale), fractures clipped exactly to the window (Liang-Barsky); v14: panel a seen nearly face-on to the section (Bernard's viewer view), DFN realisation 36 drawn in the section in 3D; square window 31.5 x 31.5 m (x -17.05..14.45, y -25..6.5) in both panels, scale 2.81 mm per m; v13: square figure, 180 x 180 mm; panels a-b and legend at the top, scale unchanged (2.81 mm per m), bottom band left free for a possible panel c; v12: figure 126 mm tall, panel a artists not clipped at the 3D axes box so the section outline shows whole; v11: window enlarged to show all 12 cross-hole sources and all receivers (x -11..11, y -25..6.5 m), same 2.81 mm per m scale as Fig. 1a, so panel b is larger than Fig. 1a; v10: fault lines thinner (traces 0.9 pt, model cores 0.8 pt); v9: faults and fractures darker grey (faults #7a7a7a, fractures #a0a0a0, fault surfaces alpha 0.22); v8: all faults and fractures light grey; pair lines width proportional to the pre-stimulation injection rate of the source test (Qpre, FLD3 pairs.csv), 0.15 pt floor; 'b.' moved to the panel top; v7: v6 overflowed at true scale, so figure 180 x 120 mm, fault surfaces clipped at 14 m and boreholes at 17 m from the section centre; v6: 3D panel a at the Fig. 1a scale too (2.81 mm per m for lengths normal to the view direction, set via box zoom and checked on the render); v5: panel b at exactly the window and scale of Fig. 1a (v24), 2.81 mm per m; v4: legend in 3 columns, fits; v3: panel b shows only pairs that responded in at least one campaign (FLD3 class_3 both, gained or lost); v2: model-to-plane shift from the model well positions, model fault cores coloured S1/S3 (nearest trace), chords drawn between model well nodes, window extended to include PRP1-1): test set-up and model section.
a. 3D (orthographic): S1/S3 fault-zone surfaces (geological model, GTS viewer), INJ/PRP/FBS boreholes, repeat (pre/post) cross-hole source-receiver pairs
   (12 sources tested in both campaigns x 17 receivers, FLD3), the 2D model section (best-fit plane of the INJ and PRP boreholes, = Fig. 1a plane) with its
   fault intersections drawn bold, and the out-of-plane offset of each interval (stems).
b. The section in the same frame and orientation as Fig. 1a: best-fit DFN of M-B network 36 (grey, by log T), fault cores thick, drained tunnel, intervals,
   the same source-receiver pairs as in-plane chords, and the model's critical-path backbone (pre-stimulation, 10 injection intervals).
usage (from isc_in/src): python3 scripts/fig_setup_v16.py <out stem>"""
import sys, os, json, base64, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D as L
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load
OUT = sys.argv[1]; assert not os.path.exists(OUT + ".png")
AUD = "/home/claude/audited"; EX = AUD + "/dfnhm/examples"
SPC, INK = "#8a8a8a", "#222222"; CS1 = CS3 = "#7a7a7a"; FRC = "#a0a0a0"; QMAX, LWQ = 666.67, 2.6; lwq = lambda q: np.maximum(LWQ*np.asarray(q, float)/QMAX, 0.15)   # light grey faults/fractures; line width proportional to rate (pt per QMAX mL/min)
BHC = {"INJ": "#0a6cff", "PRP": "#e8202a", "FBS": "#00a99d"}
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC})
# ---- geometry
G = json.load(open(AUD + "/dfnhm/field/site_geom.json")); c0 = np.array(G["c0"]); Vt = np.array(G["Vt"])
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
up = lambda P: c0 + np.atleast_2d(P)[:, :1]*Vt[1] - np.atleast_2d(P)[:, 1:2]*Vt[0]                     # section (x, y) -> 3D
nrm = Vt[2]/np.linalg.norm(Vt[2])
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
s = open("data/viewer/gts.html", encoding="utf-8").read(); i = s.find("Plotly.newPlot("); j = s.find("[", i); data, _ = json.JSONDecoder().raw_decode(s[j:])
arr = lambda v: np.frombuffer(base64.b64decode(v["bdata"]), dtype=v["dtype"]).astype(float).reshape([int(x) for x in v["shape"].split(",")]) if isinstance(v, dict) and "shape" in v else (np.frombuffer(base64.b64decode(v["bdata"]), dtype=v["dtype"]).astype(float) if isinstance(v, dict) else np.asarray(v, float))
FZ = {}
for t in data:
    n = t.get("name", "")
    if n.endswith("fault zone") and t.get("type") == "surface": FZ[n.split()[0]] = (arr(t["x"]), arr(t["y"]), arr(t["z"]))
FL3 = pd.read_csv(EX + "/out/fld3/pairs.csv"); SRC = sorted(FL3.source.unique()); RCV = sorted(set(FL3.obs) | set(FL3.source))
SRC_D = sorted(pd.read_csv(AUD + "/data/cri_paired_D_v12.csv").source.unique())
P3 = lambda k: M.loc[k, ["x", "y", "z"]].values.astype(float)
ctr = np.array([P3(k) for k in RCV]).mean(0)
XL, YL = (-17.05, 14.45), (-25.0, 6.5)      # v14: square, centred in x on the intervals (x -10.2..7.6); v11-13: (-11..11, -25..6.5)
#        # v11: all sources/receivers (x -10.2..7.6, y -23.5..5.2) + margin; was the Fig. 1a window (-9..11, -21.5..5.4)                                                                      # Fig. 1a (v24) window, plane frame
S3D_MM = S_MM = min(0.315*180/20.0, 0.63*120/26.9)                  # Fig. 1a (v24) scale, mm per m, from its own window (20 x 26.9 m)                                      # Fig. 1a scale (mm per m): map axes 0.315 x 180 mm wide, 0.63 x 120 mm tall, equal aspect
FH = 180.0; Y0 = 72.0                                                # Y0: bottom of panels a-b (mm)
fig = plt.figure(figsize=(180/25.4, FH/25.4))
# ---- a. 3D
ax = fig.add_axes([0.0, Y0/FH, 0.49, 1 - (Y0 + 1)/FH], projection="3d", proj_type="ortho"); ax.set_axis_off()
for z, (X, Y, Z) in FZ.items():
    c_ = CS1 if z.startswith("S1") else CS3; P = np.stack([X, Y, Z], -1); keep = np.linalg.norm(P - ctr, axis=-1) <= 18
    quads = [P[a_:a_ + 2, b_:b_ + 2][[0, 0, 1, 1], [0, 1, 1, 0]] for a_ in range(P.shape[0] - 1) for b_ in range(P.shape[1] - 1) if keep[a_:a_ + 2, b_:b_ + 2].all()]
    ax.add_collection3d(Poly3DCollection(quads, facecolor=c_, edgecolor="none", alpha=0.22))
corn = up(np.array([[XL[0], YL[0]], [XL[1], YL[0]], [XL[1], YL[1]], [XL[0], YL[1]]]))
ax.add_collection3d(Poly3DCollection([corn], facecolor="#9ec5f0", edgecolor="#2a6fdb", lw=0.8, alpha=0.25))
for z, f in G["faults"].items():                                                                         # fault traces in the section, bold, clipped to the window
    ss = np.linspace(f["smin"], f["smax"], 200); p = np.array(f["c"]) + ss[:, None]*np.array(f["t"])
    k = (p[:, 0] >= XL[0]) & (p[:, 0] <= XL[1]) & (p[:, 1] >= YL[0]) & (p[:, 1] <= YL[1])
    if k.sum() > 1: q = up(p[k]); ax.plot(q[:, 0], q[:, 1], q[:, 2], c=CS1 if z.startswith("S1") else CS3, lw=0.9, zorder=10)
for k, v in bh.items():
    if k[:3] not in BHC: continue
    kk = np.linalg.norm(v - ctr, axis=1) <= 19
    if kk.sum() < 2: continue
    w = v[kk]; ax.plot(w[:, 0], w[:, 1], w[:, 2], c=BHC[k[:3]], lw=0.9 if k[:3] != "FBS" else 0.6); ax.text(*w[-1], " " + k, fontsize=5.4, color=BHC[k[:3]])
D = np.load(EX + "/out/best_dfn/mb.npz", allow_pickle=True); B = np.load(EX + "/out/perc_best_v2/mb.npz", allow_pickle=True)
W_ = {n: p for n, p in zip(B["wells_names"], B["wells_xy"])}; SHIFT = np.median([W_[k] - np.array(G["intervals"][k]) for k in W_ if k in G["intervals"]], axis=0)
_sg = D["r36|seg"] - SHIFT; _ok = ~D["r36|fault"].astype(bool) & ~D["r36|bh"].astype(bool) & ~B["tun"].astype(bool)
def _clip(q_):                                                           # Liang-Barsky clip of one segment to the window
    (x0, y0), (x1, y1) = q_; dx, dy = x1 - x0, y1 - y0; t0, t1 = 0.0, 1.0
    for p_, r_ in ((-dx, x0 - XL[0]), (dx, XL[1] - x0), (-dy, y0 - YL[0]), (dy, YL[1] - y0)):
        if p_ == 0:
            if r_ < 0: return None
        else:
            t_ = r_/p_
            if p_ < 0: t0 = max(t0, t_)
            else: t1 = min(t1, t_)
    return None if t0 >= t1 else np.array([[x0 + t0*dx, y0 + t0*dy], [x0 + t1*dx, y0 + t1*dy]])
_sg = [c_ for c_ in (_clip(q_) for q_ in _sg[_ok]) if c_ is not None]
ax.add_collection3d(Line3DCollection([up(q_) for q_ in _sg], colors=FRC, linewidths=0.3, alpha=0.9))
print("model seg extent", (D["r36|seg"] - SHIFT).reshape(-1, 2).min(0), (D["r36|seg"] - SHIFT).reshape(-1, 2).max(0))
ax.add_collection3d(Line3DCollection([np.vstack([P3(a_), P3(b_)]) for a_, b_ in zip(FL3.source, FL3.obs)], colors="#2a6fdb", linewidths=lwq(FL3.Qpre), alpha=0.35))
for k in RCV:
    p = P3(k); q = p - ((p - c0) @ nrm)*nrm
    ax.plot(*np.c_[p, q], c="#555555", lw=0.6, ls=":")
    ax.scatter(*p, s=26 if k in SRC else 7, c=("#1f4e9c" if k in SRC_D else "white") if k in SRC else "white", edgecolor="#1f4e9c" if k in SRC else "#444444", lw=0.8, depthshade=False, zorder=12)
az_ = np.degrees(np.arctan2(nrm[1], nrm[0])); el_ = np.degrees(np.arcsin(abs(nrm[2]))); ax.view_init(elev=el_ + 22, azim=az_ + 12)
def _edge_angle():                                                      # screen angle of the section's x axis
    fig.canvas.draw(); M_ = ax.get_proj(); e_ = up(np.array([[0.0, 0.0], [10.0, 0.0]]))
    xy = np.array([ax.transData.transform(proj3d.proj_transform(*p, M_)[:2]) for p in e_]); d_ = xy[1] - xy[0]
    return np.degrees(np.arctan2(d_[1], d_[0]))
from mpl_toolkits.mplot3d import proj3d
ROLL = 0.0
for _ in range(4):
    ROLL -= _edge_angle(); ax.view_init(elev=el_ + 22, azim=az_ + 12, roll=ROLL)
print("roll %.1f, residual edge angle %.2f deg" % (ROLL, _edge_angle()))
WC = up(np.array([[np.mean(XL), np.mean(YL)]]))[0]; hw = 15; ax.set_xlim(WC[0] - hw, WC[0] + hw); ax.set_ylim(WC[1] - hw, WC[1] + hw); ax.set_zlim(WC[2] - hw, WC[2] + hw); ax.set_box_aspect((1, 1, 1))   # centred on the section window
from mpl_toolkits.mplot3d import proj3d
def _mm_per_m():                                                    # display scale of a 1 m segment normal to the view direction
    fig.canvas.draw(); a_, e_ = np.radians(ax.azim), np.radians(ax.elev)
    u_ = np.array([-np.sin(a_), np.cos(a_), 0.0]); p0, p1 = ctr, ctr + u_
    xy = [ax.transData.transform(proj3d.proj_transform(*p, ax.get_proj())[:2]) for p in (p0, p1)]
    return np.hypot(*(xy[1] - xy[0]))/fig.dpi*25.4
def _corner_bbox_mm():                                               # extent of the section outline on the page (mm) vs the axes box
    fig.canvas.draw(); M_ = ax.get_proj(); xy = np.array([ax.transData.transform(proj3d.proj_transform(*p, M_)[:2]) for p in corn])/fig.dpi*25.4
    bb = ax.get_window_extent(); return np.ptp(xy[:, 0]), np.ptp(xy[:, 1]), bb.width/fig.dpi*25.4, bb.height/fig.dpi*25.4
ZM = 1.0
for _ in range(4):
    w_, h_, aw_, ah_ = _corner_bbox_mm(); ZM *= min((aw_ - 4)/w_, (ah_ - 4)/h_); ax.set_box_aspect((1, 1, 1), zoom=ZM)
print("panel a outline %.1f x %.1f mm in a %.1f x %.1f mm box" % _corner_bbox_mm())
print("panel a: %.3f mm/m (zoom %.3f)" % (_mm_per_m(), ZM))
for _a in list(ax.collections) + list(ax.lines) + list(ax.texts): _a.set_clip_on(False)
fig.text(0.01, 0.97, "a.", fontweight="bold", fontsize=9, va="top")
# ---- b. section
D = np.load(EX + "/out/best_dfn/mb.npz", allow_pickle=True); B = np.load(EX + "/out/perc_best_v2/mb.npz", allow_pickle=True)
W_ = {n: p for n, p in zip(B["wells_names"], B["wells_xy"])}; SHIFT = np.median([W_[k] - np.array(G["intervals"][k]) for k in W_ if k in G["intervals"]], axis=0)
seg = D["r36|seg"] - SHIFT; lt = D["r36|logT"]; fa = D["r36|fault"].astype(bool); bhs = D["r36|bh"].astype(bool); tn = B["tun"].astype(bool)
BW_, BH_ = S_MM*(XL[1] - XL[0]), S_MM*(YL[1] - YL[0]); bx = fig.add_axes([1 - (BW_ + 3)/180, (Y0 + 6)/FH, BW_/180, BH_/FH])
mid = seg.mean(1); win = (mid[:, 0] > XL[0] - 2) & (mid[:, 0] < XL[1] + 2) & (mid[:, 1] > YL[0] - 2) & (mid[:, 1] < YL[1] + 2) & ~bhs
nrmT = matplotlib.colors.Normalize(-11, -5); gcm = matplotlib.colors.LinearSegmentedColormap.from_list("g", ["#e3e3e3", "#4a4a4a"])
o = win & ~fa & ~tn; bx.add_collection(LineCollection(seg[o], colors=FRC, lw=0.45))
o = np.where(win & fa & ~tn)[0]; mo = seg[o].mean(1); best = []
for z, f in G["faults"].items():
    c = np.array(f["c"]); t = np.array(f["t"]); n_ = np.array([-t[1], t[0]]); best.append(np.abs((mo - c) @ n_))
zc = np.array(list(G["faults"].keys()))[np.argmin(np.array(best), axis=0)]
bx.add_collection(LineCollection(seg[o], colors=[CS1 if z.startswith("S1") else CS3 for z in zc], lw=0.8, alpha=1.0, zorder=1.5))
bx.add_collection(LineCollection(seg[win & tn], colors="#9a9a9a", lw=2.6))
bk = B["pre|backbone"]; bx.add_collection(LineCollection(seg[bk], colors="#8e44ad", lw=1.1, zorder=4))
IV = {k: W_[k] - SHIFT for k in W_}
RSP = FL3[FL3.class_3.isin(["both", "gained", "lost"])]
KR = [(a_ in IV and b_ in IV) for a_, b_ in zip(RSP.source, RSP.obs)]; R_ = RSP[KR]
bx.add_collection(LineCollection([np.vstack([IV[a_], IV[b_]]) for a_, b_ in zip(R_.source, R_.obs)], colors="#2a6fdb", lw=lwq(R_.Qpre), alpha=0.5, zorder=2))
for k, p in IV.items():
    if k not in RCV: continue
    bx.scatter(*p, s=26 if k in SRC else 7, c=("#1f4e9c" if k in SRC_D else "white") if k in SRC else "white", edgecolor="#1f4e9c" if k in SRC else "#444444", lw=0.8, zorder=6)
bx.set_xlim(*XL); bx.set_ylim(*YL); bx.set_aspect("equal"); bx.set_xticks([]); bx.set_yticks([])
for sp in bx.spines.values(): sp.set_color(SPC)
bx.plot([XL[1] - 6, XL[1] - 1], [YL[0] + 1.2]*2, c="k", lw=1); bx.text(XL[1] - 3.5, YL[0] + 1.6, "5 m", ha="center", fontsize=6)
fig.text(bx.get_position().x0 - 0.035, bx.get_position().y1, "b.", fontweight="bold", fontsize=9, va="top")
fig.legend([L([], [], c=CS1, lw=0.9), L([], [], c=FRC, lw=0.8), L([], [], marker="s", ls="", ms=7, mfc="#9ec5f0", mec="#2a6fdb", alpha=0.6),
            L([], [], ls="", marker="o", ms=5, mfc="#1f4e9c", mec="#1f4e9c"), L([], [], ls="", marker="o", ms=5, mfc="white", mec="#1f4e9c"), L([], [], ls="", marker="o", ms=3, mfc="white", mec="#444444"),
            L([], [], c="#2a6fdb", lw=1.0, alpha=0.6), L([], [], c="#555555", lw=0.8, ls=":"), L([], [], c="#8e44ad", lw=1.2), L([], [], c="w", lw=0), *[L([], [], c="#2a6fdb", lw=float(lwq(q_)), alpha=0.6) for q_ in (10, 50, 200, 667)]],
           ["fault zones S1, S3 (surfaces, traces, model cores)", "model fractures (DFN realisation 36)", "2D model section (borehole plane)", f"source, repeated; derivative analysis ({len(SRC_D)})",
            f"source, repeated; couplings only ({len(SRC) - len(SRC_D)})", "receiver interval", f"pairs: all {len(FL3)} (a), responding {len(RSP)} (b)", "offset of interval from the section",
            "model critical path (pre-stimulation)", "line width: injection rate, pre-stimulation", "10 mL/min", "50 mL/min", "200 mL/min", "667 mL/min"],
           loc="upper center", ncol=4, fontsize=5.4, frameon=False, bbox_to_anchor=(0.5, (Y0 - 4)/FH), handlelength=1.6, columnspacing=1.0)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf", dpi=300); print("saved", OUT)
_bb = bx.get_window_extent(fig.canvas.get_renderer()); print("panel b: %.2f x %.2f mm, %.3f mm/m" % (_bb.width/fig.dpi*25.4, _bb.height/fig.dpi*25.4, _bb.width/fig.dpi*25.4/(XL[1]-XL[0])))
