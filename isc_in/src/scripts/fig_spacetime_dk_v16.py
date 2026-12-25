"""Seismicity and deformation in space and time, per stimulation SPACE-TIME + PERMEABILITY variant (draft v16 of fig_spacetime_dk, from v15; v16: legend column spacing reduced and colour bar narrowed to the right (its 0 label overlapped the legend), 25 Dec 2026; v15: panel-b title shortened (overlapped c), count on two lines (overflowed), 5 m scale bar top left (overlapped the count), 25 Dec 2026; v14: wording "cross-hole pressure responses" / "added response" instead of couplings, panel-b count spelled out (events; added / before), p$_{inj}$ label (Bernard), 25 Dec 2026; v13: permeability changes in panel a from the equal-compliance pulse-test refit (out/pr/intervals.csv, dlogT_refit, tag pr-results-20261216; adopted 15 Dec), intervals without a refit (INJ2-4 not tested, PRP2-1 empty pre record) as grey x (Bernard: update with the local permeability changes), 16 Dec 2026; v12: panel-b ring moved from the HS injection point to the injection-interval midpoint and sized as in panel a, so the two rings align (Bernard), 16 Dec 2026; v10: row labels left of panel a removed, experiment name (HS..) inside panel a top right, top left for HS1 (Bernard), columns shifted left, 16 Dec 2026; v9: in panel a only the row's own stimulated interval keeps its red/blue colour, the other five stimulated intervals are grey (Bernard), 16 Dec 2026; v8: white halo (path effect) around the fault-zone names instead of a white box (Bernard), 16 Dec 2026; v7: fault-zone names (S1.0 ... S3.2) on the traces in the panel-a maps (Bernard), 16 Dec 2026; v6: column order (Bernard) a = permeability change, b = events and couplings, c = event distance vs time; row labels back on the left; v5: row labels moved to the right of panel c (Bernard), columns shifted left; v4: column order (Bernard) a = event distance vs time, b = events and couplings, c = permeability change; row labels placed in figure coordinates; v3: columns b and c switched (Bernard): permeability map is b, distance vs time is c; v2: ring in c on the injection-interval midpoint, label box above the markers, 15 Dec 2026; from fig_spacetime_v5: column c (FBG strain) replaced by the permeability change at every test interval, marker area proportional to |delta log k|, red increase, blue decrease, black edge = stimulated interval; data/aperture_all_intervals.csv (single-hole tests, campaign pre Jan 2017 -> post Mar 2017, cumulative over all stimulations; INJ2-4 not tested: grey x). Earlier notes: v5: rows in stimulation order HS2, HS4, HS5, HS3, HS8, HS1 (Bernard), S1/S3 group labels and group gap removed (fault zone named in each row label); v4: injection-pressure axis label moved above the axis (overlapped the strain label); v3: panel c narrower so the right axis label is not clipped; v2: taller page and shorter rows so the legend and colour bar clear the last row, wider gap between b and c, row labels in ink). FIELD DATA. Style of Fig. 1 (v24).
Rows: one stimulation each, S3 then S1 fault zones. Time is hours since the start of that stimulation's injection log.
a (map): borehole-plane section, +-12 m around the injection interval. Events of that stimulation (all located events, projected),
   coloured by time; fault-zone traces; test intervals; cross-hole pressure responses at the injection interval before (grey) and added (red, FLD3 class_3).
b (r-t): 3D distance of each event from the injection point vs time, size by magnitude; injection pressure (thin red, right axis).
c (strain vs seismicity): FBG strain change at the three sensors nearest to the injection point (30 s running median) and cumulative
   events (black step, right axis, fraction of that stimulation's total). Dotted: first time |strain change| > 20 microstrain at the nearest
   sensor; dashed: first located event.
usage (from isc_in/src): python3 scripts/fig_spacetime_v1.py <hs_x root> <out stem> <FLD3 pairs.csv>"""
import sys, os, glob, numpy as np, pandas as pd, h5py, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D as L, Line2D
import matplotlib.patheffects as pe
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load; from fault_traces import traces
SRC, OUT, FLD = sys.argv[1], sys.argv[2], sys.argv[3]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
HSC = {"HS4": ("#8073ac", "S3.1"), "HS5": ("#542788", "S3.2"), "HS1": ("#f1b6da", "S1.3"), "HS2": ("#de77ae", "S1.2"), "HS3": ("#c51b7d", "S1.1"), "HS8": ("#8e0152", "S1.0")}
ROWS = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; TMAX = 8.0; R_MAP = 12.0; THR = 20.0   # rows in stimulation order
TCM = LinearSegmentedColormap.from_list("t", ["#fde0c5", "#f59e72", "#d6604d", "#8c2d04", "#3d1302"]); TN = Normalize(0, TMAX)
CP, CG, CB = "#c0392b", "#d7301f", "#b8b8b8"
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0); HSI = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
P0 = np.vstack([v for k, v in bh.items() if k in ("INJ1", "INJ2", "PRP1", "PRP2", "PRP3")]); c0 = P0.mean(0); _, _, Vt = np.linalg.svd(P0 - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]; FT = traces(c0, Vt)
cat = pd.read_csv("data/seismic_catalogue_viewer.csv", parse_dates=["time_utc"])
def dnum(ts): return ts.map(pd.Timestamp.toordinal).values + 366 + (ts.dt.hour.values*3600 + ts.dt.minute.values*60 + ts.dt.second.values)/86400.0
cat["dn"] = dnum(cat.time_utc)
F = pd.read_csv(FLD); IVP = {k: pr(M.loc[k, ["x", "y", "z"]].values.astype(float))[0] for k in M.index}
# FBG sensors
SEN = []
for b in (1, 2, 3):
    with h5py.File(f"{SRC}/HS4/HS4/FBG_strain_data/FBG_FBS{b}_strain_all_experiments.mat", "r") as h:
        tt = h["time"][:, 0]; S = h[f"STRAIN{b}"][:]; DD = h[f"DD{b}"][:, 0]
    P = bh[f"FBS{b}"]; sb = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    for j, d in enumerate(DD): SEN.append((f"FBS{b} {d:.1f} m", np.array([np.interp(d, sb, P[:, k]) for k in range(3)]), tt, S[:, j]))
FH = 222.0; fig = plt.figure(figsize=(180/25.4, FH/25.4))
top, rh, gap = 1 - 11/FH, 27.0/FH, 3.4/FH; xc, wc = 0.045, 0.17; xa, wa = 0.245, 0.17; xb, wb = 0.505, 0.40; XLAB = 0.035   # v6: permeability map (cx), events map (ax), r-t (bx)   # v4: r-t first (bx), events map second (ax), permeability map third (cx)
ONS = []; DK = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)[["stimulated"]]   # v13: equal-compliance pulse refit
PRF = pd.read_csv("/home/claude/audited/dfnhm/examples/out/pr/intervals.csv", index_col=0)   # tag pr-results-20261216
DK["dlogk"] = PRF.dlogT_refit.reindex(DK.index); DK = DK[DK.dlogk.notna()]; KS, CUP, CDN = 45.0, "#b2182b", "#2166ac"   # marker area (pt^2) per unit |delta log k|
for i, hs in enumerate(ROWS):
    y0 = top - (i + 1)*rh - i*gap - 1.75/FH
    f = glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0]; d = pd.read_csv(f); t0 = d.time_datenum.values[0]
    th = (d.time_datenum.values - t0)*24; xi = HSI.loc[hs, ["x", "y", "z"]].values.astype(float); pi = pr(xi)[0]; iv = HSI.loc[hs, "interval"]
    g = cat[cat.hs == hs].copy(); g["th"] = (g.dn - t0)*24; g = g[(g.th >= 0) & (g.th <= TMAX)].sort_values("th")
    g["r"] = np.linalg.norm(g[["x", "y", "z"]].values.astype(float) - xi, axis=1); q = pr(g[["x", "y", "z"]].values.astype(float))
    # a. map
    ax = fig.add_axes([xa, y0, wa, rh]); ax.set_aspect("equal")
    for z, Ls in FT.items():
        for Lq in Ls: ax.plot(Lq[:, 0], Lq[:, 1], c="#9a9a9a", lw=0.7, ls=(0, (3, 2)), zorder=1)
    G0 = F[((F.source == iv) | (F.obs == iv)) & F.class_3.isin(["both", "lost"])]; G1 = F[((F.source == iv) | (F.obs == iv)) & (F.class_3 == "gained")]
    seg = lambda D: [np.vstack([IVP[a], IVP[b]]) for a, b in zip(D.source, D.obs) if a in IVP and b in IVP]
    ax.add_collection(LineCollection(seg(G0), colors=CB, lw=0.7, zorder=2)); ax.add_collection(LineCollection(seg(G1), colors=CG, lw=1.3, zorder=3))
    ax.scatter(q[:, 0], q[:, 1], s=2.2, c=TCM(TN(g.th.values)), lw=0, alpha=0.85, zorder=4, rasterized=True)
    for k, p in IVP.items(): ax.plot(*p, "o", ms=2.6, mfc="white", mec="#333333", mew=0.6, zorder=5)
    ax.plot(*IVP[iv], "o", ms=9, mfc="none", mec=HSC[hs][0], mew=1.4, zorder=6)   # v12: same position and size as panel a
    ax.set_xlim(pi[0] - R_MAP, pi[0] + R_MAP); ax.set_ylim(pi[1] - R_MAP, pi[1] + R_MAP); ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values(): s_.set_color(SPC); s_.set_linewidth(0.7)
    ax.text(0.03, 0.04, f"{len(g)} events\n+{len(G1)} added / {len(G0)} before", transform=ax.transAxes, fontsize=5.4, color=INK, bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.3), zorder=7)
    if i == len(ROWS) - 1: ax.plot([pi[0] - R_MAP + 1.5, pi[0] - R_MAP + 6.5], [pi[1] + R_MAP - 2.5]*2, c="k", lw=1); ax.text(pi[0] - R_MAP + 4, pi[1] + R_MAP - 2.0, "5 m", ha="center", fontsize=5.5)
    # b. r-t
    bx = fig.add_axes([xb, y0, wb, rh]); bp = bx.twinx()
    bp.plot(th, d.Injection_Pressure_MPa.values, c=CP, lw=0.5, alpha=0.6, zorder=1); bp.set_ylim(0, 12); bp.set_yticks([0, 5, 10])
    MA = g.MA.fillna(g.MA.min() if g.MA.notna().any() else -5).values
    bx.scatter(g.th, g.r, s=1.5 + 6*np.clip(MA + 5.5, 0, 3), c=TCM(TN(g.th.values)), lw=0, alpha=0.85, zorder=3, rasterized=True)
    bx.set_xlim(0, TMAX); bx.set_ylim(0, 22); bx.set_yticks([0, 10, 20]); bx.set_zorder(bp.get_zorder() + 1); bx.patch.set_visible(False)
    bx.set_ylabel("r (m)"); bp.tick_params(axis="y", colors=CP, labelsize=6); bp.spines["right"].set_color(CP)
    if i == 0: bp.text(1.04, 1.02, "$p_{inj}$\n(MPa)", transform=bp.transAxes, ha="center", va="bottom", fontsize=6, color=CP)
    # c. permeability change at all intervals (single-hole tests, campaign pre -> post), same window as a
    cx = fig.add_axes([xc, y0, wc, rh]); cx.set_aspect("equal")
    for z, Ls in FT.items():
        for Lq in Ls: cx.plot(Lq[:, 0], Lq[:, 1], c="#9a9a9a", lw=0.7, ls=(0, (3, 2)), zorder=1)
    for k, p in IVP.items():
        if k in DK.index:
            v = DK.loc[k, "dlogk"]; st_ = bool(DK.loc[k, "stimulated"])
            oth = st_ and k != iv   # v9: other stimulated intervals in grey
            cx.scatter(*p, s=KS*abs(v), c="#c4c4c4" if oth else (CUP if v > 0 else CDN), edgecolor="#8a8a8a" if oth else (INK if st_ else "white"),
                       lw=0.6 if oth else (0.8 if st_ else 0.4), alpha=0.9, zorder=4)
        else: cx.plot(*p, "x", ms=3, c="#9a9a9a", mew=0.7, zorder=4)
    cx.plot(*IVP[iv], "o", ms=9, mfc="none", mec=HSC[hs][0], mew=1.4, zorder=6)
    HSP = [np.array([pi[0] + (-R_MAP + d if hs == "HS1" else R_MAP - d), pi[1] + R_MAP - 1.5]) for d in (0.5, 1.5, 2.5, 3.5, 4.5, 5.5)]   # v10: keep fault names off the HS label
    placed = []   # v7: fault-zone name along each trace; first point from the left edge that clears other labels and the interval markers
    for z, Ls in sorted(FT.items()):
        for Lq in Ls:
            if Lq[-1, 0] < Lq[0, 0]: Lq = Lq[::-1]   # run left to right so the label span follows the text direction
            x0, x1, y0w, y1w = pi[0] - R_MAP, pi[0] + R_MAP, pi[1] - R_MAP, pi[1] + R_MAP
            ok = np.where((Lq[:, 0] > x0 + 0.5) & (Lq[:, 0] < x1 - 5.0) & (Lq[:, 1] > y0w + 3.5) & (Lq[:, 1] < y1w - 1.0))[0]
            ok = ok[np.argsort(Lq[ok, 0])]; found = None; best = (0.0, None)
            for j in ok:   # first position from the left with >= 2 m clearance from every interval marker; otherwise the position with the most clearance
                P = Lq[j]; sl = np.r_[0, np.cumsum(np.hypot(*np.diff(Lq[j:], axis=0).T))]; span = Lq[j:][sl <= 3.5]
                if sl[-1] < 3.5: continue
                inwin = (span[:, 0] < x1 - 0.5).all() and (span[:, 1] > y0w + 3.0).all() and (span[:, 1] < y1w - 0.8).all()
                if not inwin or any(np.hypot(*(P - Q)) <= 3.0 for Q in placed): continue
                if min(np.hypot(*(span - v).T).min() for v in HSP) < 2.2: continue   # hard exclusion around the HS label
                clr = min(np.hypot(*(span - v).T).min() for v in IVP.values())
                if clr > 2.0 and all(np.hypot(*(P - Q)) > 4.0 for Q in placed): found = j; break
                if clr > best[0]: best = (clr, j)
            if found is None and best[0] > 1.2: found = best[1]
            if found is None: continue
            j = found; P = Lq[j]
            placed.append(P); j0, j1 = max(j - 3, 0), min(j + 3, len(Lq) - 1)
            ang = np.degrees(np.arctan2(Lq[j1, 1] - Lq[j0, 1], Lq[j1, 0] - Lq[j0, 0])); ang = ang - 180 if ang > 90 else ang + 180 if ang < -90 else ang
            cx.text(P[0], P[1], z, rotation=ang, rotation_mode="anchor", ha="left", va="center", fontsize=4.8, color="#5a5a5a",
                    path_effects=[pe.withStroke(linewidth=2.0, foreground="white")], zorder=3, clip_on=True)
    cx.text(0.03, 0.04, f"{iv[:-2].upper()}-{iv[-1]}: Δlog k {DK.loc[iv, 'dlogk']:+.2f}", transform=cx.transAxes, fontsize=5.4, color=INK, bbox=dict(fc="white", ec="none", alpha=0.9, pad=0.3), zorder=8)
    tl = hs == "HS1"   # v10: experiment name inside panel a (top right; top left for HS1)
    cx.text(0.04 if tl else 0.96, 0.95, hs, transform=cx.transAxes, ha="left" if tl else "right", va="top", fontsize=7.5, fontweight="bold", color=INK,
            path_effects=[pe.withStroke(linewidth=2.2, foreground="white")], zorder=9)
    cx.set_xlim(pi[0] - R_MAP, pi[0] + R_MAP); cx.set_ylim(pi[1] - R_MAP, pi[1] + R_MAP); cx.set_xticks([]); cx.set_yticks([])
    for s_ in cx.spines.values(): s_.set_color(SPC); s_.set_linewidth(0.7)
    bx.spines["top"].set_visible(False)
    bp.spines["top"].set_visible(False); bp.spines["left"].set_visible(False)
    if i < len(ROWS) - 1:
        plt.setp(bx.get_xticklabels(), visible=False)
    else: bx.set_xlabel("time since injection start (h)")
    if i == 0:
        ax.set_title("b. Events and responses", loc="left", fontsize=7, fontweight="bold"); bx.set_title("c. Event distance vs time", loc="left", fontsize=7, fontweight="bold")
        cx.set_title("a. Permeability change", loc="left", fontsize=7, fontweight="bold")
cax = fig.add_axes([0.80, 0.058, 0.15, 0.007]); cb = fig.colorbar(plt.cm.ScalarMappable(cmap=TCM, norm=TN), cax=cax, orientation="horizontal"); cb.set_label("event time since injection start (h)", fontsize=6); cb.ax.tick_params(labelsize=6, length=2); cb.outline.set_linewidth(0.6)
fig.legend(handles=[L([], [], c=CB, lw=0.9, label="cross-hole response before"), L([], [], c=CG, lw=1.3, label="added cross-hole response"), L([], [], c="#9a9a9a", lw=0.8, ls=(0, (3, 2)), label="fault-zone trace"),
                    L([], [], c=CP, lw=0.8, alpha=0.7, label="injection pressure"), L([], [], ls="", marker="o", ms=(KS*0.5)**0.5, mfc=CUP, mec="white", label="Δlog k +0.5"), L([], [], ls="", marker="o", ms=(KS*1.0)**0.5, mfc=CUP, mec="white", label="+1"),
                    L([], [], ls="", marker="o", ms=(KS*2.0)**0.5, mfc=CUP, mec="white", label="+2"), L([], [], ls="", marker="o", ms=(KS*1.0)**0.5, mfc=CDN, mec="white", label="−1 (decrease)"),
                    L([], [], ls="", marker="o", ms=(KS*1.0)**0.5, mfc="white", mec=INK, label="stimulated interval (this row)"), L([], [], ls="", marker="o", ms=(KS*1.0)**0.5, mfc="#c4c4c4", mec="#8a8a8a", label="other stimulated intervals"), L([], [], ls="", marker="x", ms=4, c="#9a9a9a", label="not tested or no refit")],
           loc="lower left", ncol=4, fontsize=5.6, columnspacing=1.0, handlelength=1.6, frameon=False, bbox_to_anchor=(0.01, 0.005))
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf", dpi=300); print("saved", OUT)

