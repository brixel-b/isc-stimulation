"""Two maps, same extent and background (events within +-3 m of the view plane, interval rings by db):
a. links that responded before AND after stimulation (FLD3 'both' with paired fits), coloured by dlog S_app
b. new couplings (FLD3 'gained': no response before, response after) and lost couplings
Data: data/cri_paired_D.csv (36 paired links), dfnhm FLD3 pairs.csv (class_3), aperture_all_intervals.csv."""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D as L
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load
OUT = "/home/claude/audited/figures_out/connections_three_maps_16"; assert not os.path.exists(OUT + ".png")
SLAB = 3.0; INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
BH = ("INJ1", "INJ2", "PRP1", "PRP2", "PRP3")
P0 = np.vstack([v for k, v in bh.items() if k in BH]); c0 = P0.mean(0); _, _, Vt = np.linalg.svd(P0 - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
cat = pd.read_csv("data/seismic_catalogue_viewer.csv").dropna(subset=["MA"]); X = cat[["x", "y", "z"]].values.astype(float)
pairs = pd.read_csv("data/cri_paired_D.csv"); pairs["dlogS"] = np.log10(pairs.S1 / pairs.S0)
G = pd.read_csv("/home/claude/audited/dfnhm/examples/out/fld3/pairs.csv")
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); A["sig"] = A.dlogk.abs() >= 2 * A.se_d
C_OPEN, C_CLOSE, C_NS, C_GAIN, C_LOST = "#1b9e77", "#d95f02", "#9a9a9a", "#d1452f", "#8e44ad"
SCM = LinearSegmentedColormap.from_list("dS", ["#0b3b7a", "#3a86d6", "#a9cdf0", "#ececec", "#e6b98a", "#b5782e", "#6b3d0f"]); snrm = TwoSlopeNorm(0, -1.0, 1.0)
HSC = {"HS4": ("#8073ac", "HS4 (S3.1)"), "HS5": ("#542788", "HS5 (S3.2)"), "HS1": ("#f1b6da", "HS1 (S1.3)"), "HS2": ("#de77ae", "HS2 (S1.2)"),
       "HS3": ("#c51b7d", "HS3 (S1.1)"), "HS8": ("#8e0152", "HS8 (S1.0)")}
E = pr(X); keep = np.abs((X - c0) @ Vt[2]) < SLAB; XL, YL = (-9.0, 11.0), (-21.5, 5.4)   # same extent as the campaign-overview map
coll = np.array([v[0] for kk, v in bh.items() if kk in BH]).mean(0); polys = []
for t in tun:
    if np.min(np.linalg.norm(t["v"] - coll, axis=1)) > 12 or np.ptp(t["v"][:, 2]) > 10 and t["v"][:, 2].mean() > 40: continue
    p = pr(t["v"]); polys += [p[[a_, b_, c_]] for a_, b_, c_ in zip(t["i"], t["j"], t["k"])]
import json as _json
_G = _json.load(open("/home/claude/audited/dfnhm/field/site_geom.json")); _cg, _Vg = np.array(_G["c0"]), np.array(_G["Vt"])
def _clip(p, q):
    t0, t1 = 0.0, 1.0; d = q - p
    for k, (lo, hi) in enumerate((XL, YL)):
        for bound, sgn in ((lo, -1), (hi, 1)):
            if abs(d[k]) < 1e-12: continue
            t = (bound - p[k]) / d[k]
            if sgn * d[k] > 0: t1 = min(t1, t)
            else: t0 = max(t0, t)
    return (p + t0 * d, p + t1 * d) if t0 < t1 else None
FTR = {}
for fn, f in _G["faults"].items():
    c, t = np.array(f["c"]), np.array(f["t"]); ends = [c + s_ * t for s_ in (f["smin"], f["smax"])]
    P = [pr(_cg + e[0] * _Vg[1] - e[1] * _Vg[0])[0] for e in ends]; cl = _clip(P[0], P[1])
    if cl is not None: FTR[fn] = cl
from fault_traces import traces
FT = traces(c0, Vt); CS1, CS3 = "#e66101", "#2e8b3a"; FTX = {"S3.2": 13.0, "S1.3": 4.3, "S1.1": 5.0, "S1.2": 6.0}   # as in the campaign overview
RS = lambda db: 18 + 1.6 * abs(db)
def base(ax, title):
    ax.add_collection(PolyCollection(polys, facecolor="#e4e4e4", edgecolor="none", zorder=0))
    for z, Ls in FT.items():          # real fault traces (fault surfaces cut by the view plane), as in the campaign overview figure
        c_ = CS1 if z.startswith("S1") else CS3
        for l in Ls:
            k = (l[:, 0] > XL[0]) & (l[:, 0] < XL[1]) & (l[:, 1] > YL[0]) & (l[:, 1] < YL[1])
            if k.sum() < 2: continue
            ax.plot(l[k, 0], l[k, 1], c=c_, lw=0.9, alpha=.4, ls=(0, (4, 2)), zorder=1.1)
            seg_ = l[k]; seg_ = seg_[np.argsort(seg_[:, 0])]; xr_ = seg_[-1, 0] - FTX.get(z, 0.5)
            j = np.searchsorted(seg_[:, 0], xr_).clip(1, len(seg_) - 1); y_ = np.interp(xr_, seg_[:, 0], seg_[:, 1])
            d_ = seg_[j] - seg_[j - 1]; ang_ = np.degrees(np.arctan2(d_[1], d_[0]))
            ax.text(xr_, y_ + 0.4, z, rotation=ang_, rotation_mode="anchor", ha="right", va="bottom", fontsize=5.3, color=c_, alpha=.6, zorder=4, transform_rotates_text=True)
    for hs in ("HS4", "HS5", "HS8", "HS1", "HS2", "HS3"):
        m = keep & (cat.hs.values == hs); ax.scatter(E[m, 0], E[m, 1], s=2.0, c=HSC[hs][0], alpha=.6, lw=0, zorder=2.5, rasterized=True)
    for iv, r in A.reindex(A.db_um.abs().sort_values(ascending=False).index).iterrows():
        p = pr(M.loc[iv].values)[0]; cc = (C_OPEN if r.db_um > 0 else C_CLOSE) if r.sig else C_NS
        ax.scatter(*p, s=RS(r.db_um), facecolor="none", edgecolor=cc, lw=1.2 if r.sig else 0.7, ls="-" if (r.db_um > 0 or not r.sig) else (0, (2, 1.2)), zorder=3)
    mp = pr(M.values); ax.scatter(mp[:, 0], mp[:, 1], s=7, c="white", edgecolor="#555555", lw=.5, zorder=3.5)
    ax.set_aspect("equal"); ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([]); ax.set_yticks([]); [(sp.set_visible(True), sp.set_color("#8a8a8a"), sp.set_linewidth(0.7)) for sp in ax.spines.values()]; ax.set_title(title, loc="left", fontsize=7.2, fontweight="bold")
    ax.plot([-8.3, -3.3], [-20.6, -20.6], c="k", lw=1.1); ax.text(-5.8, -20.2, "5 m", ha="center", va="bottom", fontsize=6.3)
seg = lambda r: (pr(M.loc[r.source].values)[0], pr(M.loc[r.obs].values)[0])
from matplotlib.colors import LogNorm
K = pd.read_csv("/home/claude/audited/dfnhm/examples/out/fld3_gained_kin/gained_kinematics.csv"); K = K[K.source.str[:4] != K.obs.str[:4]]   # cross-borehole only
LW = lambda v: 0.7 if not (np.isfinite(v) and v > 0) else 0.7 + 4.3 * float(np.clip((np.log10(v) - np.log10(3e-4)) / (np.log10(0.1) - np.log10(3e-4)), 0, 1))
RAMP = LinearSegmentedColormap.from_list("r", ["#f6c9bd", "#e8826b", "#d1452f", "#8f1d0e", "#4a0a03"])
pairs = pairs[pairs.source.str[:4] != pairs.obs.str[:4]].reset_index(drop=True); pairs["dlogT"] = np.log10(pairs.T1 / pairs.T0)   # cross-borehole only
LWT = lambda v: 0.7 + 4.3 * float(np.clip(abs(v) / 1.0, 0, 1))
W, H = 7.4, 4.4; fig = plt.figure(figsize=(W, H)); mw, mh = 2.05 / W, 2.05 * (YL[1] - YL[0]) / (XL[1] - XL[0]) / H; y0 = 0.25
ax = fig.add_axes([0.035, y0, mw, mh]); ax2 = fig.add_axes([0.035 + mw + 0.012, y0, mw, mh]); bx = fig.add_axes([0.035 + 2 * mw + 0.012 + 0.045, y0, mw, mh])
cax1 = fig.add_axes([0.035, y0 - 0.06, 2 * mw + 0.012, 0.009]); cax2 = fig.add_axes([0.035 + 2 * mw + 0.012 + 0.045, y0 - 0.06, mw, 0.009])
EK = pd.read_csv("/home/claude/audited/dfnhm/examples/out/fld3_gained_kin/existing_kinematics.csv")
pairs = pairs.merge(EK[["source", "obs", "dpQ600"]], on=["source", "obs"], how="left")
for a_, col, ttl in ((ax, "dlogS", f"a.  Existing (n = {len(pairs)}): Δlog $S_{{app}}$"), (ax2, "dlogT", f"b.  Existing (n = {len(pairs)}): Δlog T")):
    base(a_, ttl)
    for i_ in pairs.dpQ600.sort_values().index:
        r = pairs.loc[i_]; p, q = seg(r)
        a_.plot([p[0], q[0]], [p[1], q[1]], c=SCM(snrm(r[col])), lw=LW(r.dpQ600), solid_capstyle="round", zorder=2)
RC = pd.read_csv("/home/claude/audited/dfnhm/examples/out/fld3_gained_kin/reciprocity.csv"); RC = RC[RC.strong]
for a_ in (ax, ax2):   # asymmetric links (tested both ways, > 2x beyond reciprocity): arrow toward the receiver of the stronger direction
    for r in RC.itertuples():
        A_, B_ = (r.A, r.B) if (r.a_dpQ if np.isfinite(r.a_dpQ) else np.sign(r.a_dpQ)) > 0 else (r.B, r.A)
        p = pr(M.loc[A_].values)[0]; q = pr(M.loc[B_].values)[0]; u = (q - p) / np.linalg.norm(q - p)
        tt = np.linspace(0, 1, 400)[:, None]; pts = p + tt * (q - p); vis = pts[(pts[:, 0] > XL[0] + 1) & (pts[:, 0] < XL[1] - 1) & (pts[:, 1] > YL[0] + 1) & (pts[:, 1] < YL[1] - 1)]
        m = vis.mean(0) if len(vis) else 0.5 * (p + q)   # middle of the visible part of the link
        a_.annotate("", xy=m + 0.9 * u, xytext=m - 0.9 * u, arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.3", color="#111111", lw=1.0), zorder=4.5)
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=SCM, norm=snrm), cax=cax1, orientation="horizontal")
cb.set_ticks([-1, -0.5, 0, 0.5, 1]); cb.set_label(r"change after stimulation, Δlog (a: $S_{app}$, blue = faster; b: $T$, brown = higher)", fontsize=6.3); cb.ax.tick_params(labelsize=6)
nrm = LogNorm(30, 1e5); cm = plt.get_cmap("seismic")
base(bx, f"c.  New (n = {len(K)}): detection time")
for _, r in K.sort_values("t_det_s", ascending=False).iterrows():
    p, q = seg(r); bx.plot([p[0], q[0]], [p[1], q[1]], c=cm(nrm(r.t_det_s)), lw=LW(r.dpQ600), solid_capstyle="round", zorder=2)
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cm, norm=nrm), cax=cax2, orientation="horizontal")
cb.set_label("time to sustained response > 3σ (s)\nblue = faster, red = slower", fontsize=6.3); cb.ax.tick_params(labelsize=6)
cax1.legend([L([], [], c="#555555", lw=LW(v)) for v in (0, 1e-3, 1e-2, 0.07)], ["≤ 0", "0.001", "0.01", "0.07"], title="arrow: link tested both ways, response > 2× stronger in this direction\nline width, all maps: Δp/Q at 600 s (kPa per mL/min)", title_fontsize=5.6, loc="upper center", bbox_to_anchor=(0.5, -7.5), ncol=4, fontsize=5.6, frameon=False, columnspacing=1.2, handlelength=2.2)
evh = [L([], [], ls="", marker="o", ms=3.5, mfc=HSC[h][0], mec="none") for h in HSC]
fig.legend(evh, [f"{HSC[h][1]}: {int((keep & (cat.hs.values == h)).sum())}" for h in HSC], loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=6, fontsize=5.6, frameon=False,
           title=f"events within ±{SLAB:.0f} m of the view plane", title_fontsize=6.3, handletextpad=0.1, columnspacing=0.8)
fig.savefig(OUT + ".png", dpi=300, bbox_inches="tight"); fig.savefig(OUT + ".pdf", dpi=300, bbox_inches="tight"); print("ok")
