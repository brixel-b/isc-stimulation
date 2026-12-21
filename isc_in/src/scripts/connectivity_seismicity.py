"""Small multiples: change in link connectivity (Barker, as panel c of the connectivity map) with the seismic cloud of each HS experiment."""
import sys, os, glob, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load
from fault_traces import traces
MODEL = sys.argv[1] if len(sys.argv) > 1 else "barker"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
P = np.vstack([v for k, v in bh.items() if k in ("INJ1","INJ2","PRP1","PRP2","PRP3")]); c0 = P.mean(0)
_, _, Vt = np.linalg.svd(P - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
FT = traces(c0, Vt)
o = pd.read_csv("data/connectivity_indicators.csv")
o["C"] = -np.log10(o.S_theis) if MODEL == "theis" else np.log10(o.D_barker)
o = o[o.source.str[:4] != o.obs.str[:4]].copy()
lo, hi = np.nanmin(o.C), np.nanmax(o.C); o["Cn"] = (o.C - lo)/(hi - lo)
rows = []
for (s, r), g in o.groupby(["source", "obs"]):
    pre, post = g[g.phase == "pre"].Cn, g[g.phase == "post"].Cn
    a = pre.iloc[0] if len(pre) else 0.0; b = post.iloc[0] if len(post) else 0.0
    if not (np.isfinite(a) and np.isfinite(b)): continue
    rows.append((s, r, b - a))
DL = pd.DataFrame(rows, columns=["source", "obs", "dC"]); DMAX = DL.dC.abs().max()
SCHEMES = {"brown": ["#6b3d0f", "#b5782e", "#d9b98a", "#bdbdbd", "#86b6e6", "#3a86d6", "#0b3b7a"],
           "purpleblue": ["#2a0845", "#5b2a86", "#9b6fc6", "#b9b3df", "#5f8fe0", "#1f5fc9", "#08245e"],
           "redviolet": ["#67001f", "#b2182b", "#e7788a", "#a59ad6", "#5f8fe0", "#1f5fc9", "#08245e"]}
SCHEME = sys.argv[2] if len(sys.argv) > 2 else "purpleblue"
DCMAP = LinearSegmentedColormap.from_list("div", SCHEMES[SCHEME])
W = lambda x: 0.25*(7.0/0.25)**x
LW = lambda x: 0.6*W(x)
coll = np.array([v[0] for k, v in bh.items() if k in ("INJ1","INJ2","PRP1","PRP2","PRP3")]).mean(0)
polys = []
for t in tun:
    if np.min(np.linalg.norm(t["v"] - coll, axis=1)) > 12 or np.ptp(t["v"][:, 2]) > 10 and t["v"][:, 2].mean() > 40: continue
    p = pr(t["v"]); polys += [p[[a, b, cc]] for a, b, cc in zip(t["i"], t["j"], t["k"])]
SRC = ["inj1p1","inj1p4","inj2p4","inj2p5","prp1p1","prp1p2","prp1p3","prp2p2","inj1p2","inj1p3","inj1p5"]
HSI = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
HSD = pd.read_csv("data/hs_injection.csv").set_index("hs")
def along(b, depth):
    p = bh[b]; s_ = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    return np.array([np.interp(depth, s_, p[:, k]) for k in range(3)])
files = sorted(glob.glob("data/seismic/hs*SeimicCould.txt"), key=lambda f: int(os.path.basename(f)[2]))
fig, axs = plt.subplots(2, 3, figsize=(7.48, 5.6), layout="constrained"); axs = axs.ravel()
axo = fig.add_axes([0, 0, 0.1, 0.1]); axo.set_in_layout(False)
# --- locator: same projection, zoomed out ---
allp = []
for t in tun:
    p = pr(t["v"]); allp += [p[[a, b, cc]] for a, b, cc in zip(t["i"], t["j"], t["k"])]
axo.add_collection(PolyCollection(allp, facecolor="#d9d9d9", edgecolor="none", zorder=0))
for z, L in FT.items():
    for l in L: axo.plot(l[:, 0], l[:, 1], c="#f08a24" if z.startswith("S1") else "#3a9e5c", lw=0.7, alpha=.5, zorder=1)
for k, v in bh.items():
    if k == "SBH1": continue
    p = pr(v); axo.plot(p[:, 0], p[:, 1], c="#9e9e9e", lw=0.5, zorder=2)
X0, X1, Y0, Y1 = -20, 17, -31, 6
axo.add_patch(plt.Rectangle((X0, Y0), X1 - X0, Y1 - Y0, fill=False, ec="k", lw=0.9, zorder=3))
axo.text(X1 + 1.5, Y0 + 1, "a–f", fontsize=8, va="bottom", ha="left")
axo.text(0.97, 0.03, "grey: tunnels", transform=axo.transAxes, fontsize=5.5, color="#6e6e6e", ha="right")
axo.plot([-40, -20], [-40, -40], c="k", lw=1.1); axo.text(-30, -39, "20 m", ha="center", va="bottom", fontsize=6)
axo.set_aspect("equal"); axo.set_xlim(-45, 62); axo.set_ylim(-45, 45); axo.set_xticks([]); axo.set_yticks([])
for sp in axo.spines.values(): sp.set_visible(False)
# north arrow (split-half map style), rotated to the projection of grid north onto the section plane
nv = np.array([0., 1., 0.]); dn = np.array([nv @ Vt[1], -(nv @ Vt[0])]); dn /= np.linalg.norm(dn)
R = np.array([[dn[1], dn[0]], [-dn[0], dn[1]]])           # maps screen-up (0,1) onto dn
rot = lambda pts: (R @ np.array(pts).T).T
na = axo.inset_axes([-0.04, 0.58, 0.3, 0.42])
na.add_patch(plt.Polygon(rot([(0, 1), (-0.38, -0.65), (0, -0.3)]), closed=True, fc="k", ec="k", lw=0.8))
na.add_patch(plt.Polygon(rot([(0, 1), (0.38, -0.65), (0, -0.3)]), closed=True, fc="w", ec="k", lw=0.8))
tx, ty = 1.45*dn; na.text(tx, ty, "N", ha="center", va="center", fontsize=8, fontweight="bold")
na.set_xlim(-1.6, 1.6); na.set_ylim(-1.6, 1.6); na.set_aspect("equal"); na.axis("off")


for ax, f, lab in zip(axs, files, "abcdef"):
    hs = os.path.basename(f)[:3].upper(); X = np.loadtxt(f, delimiter=",")
    ax.add_collection(PolyCollection(polys, facecolor="#e4e4e4", edgecolor="none", zorder=0))
    for k, v in bh.items():
        if k not in ("INJ1","INJ2","PRP1","PRP2","PRP3","SBH4","FBS1","FBS2"): continue
        p = pr(v); main = k[:3] in ("INJ", "PRP")
        ax.plot(p[:, 0], p[:, 1], c="#d4d4d4", lw=0.9 if main else 0.5, zorder=1)
        if main: ax.text(p[-1, 0], p[-1, 1] - 1.2, k, ha="center", va="top", fontsize=5.5, color="#7a7a7a")
    for _, r in DL.reindex(DL.dC.abs().sort_values().index).iterrows():
        a, b = pr(M.loc[r.source].values)[0], pr(M.loc[r.obs].values)[0]
        ax.plot([a[0], b[0]], [a[1], b[1]], c=DCMAP(0.5 + 0.5*r.dC/DMAX), lw=LW(abs(r.dC)/DMAX), alpha=.85, zorder=2, solid_capstyle="round")
    q = pr(X); ax.scatter(q[:, 0], q[:, 1], s=2.5 if len(X) > 1000 else 5, c="#c2185b", alpha=.35 if len(X) > 1000 else .6, lw=0, zorder=3, rasterized=True)
    mp = pr(M.values); ax.scatter(mp[:, 0], mp[:, 1], s=6, c="white", edgecolor="#555555", lw=.5, zorder=4)
    for s in SRC: p = pr(M.loc[s].values)[0]; ax.scatter(*p, marker="*", s=40, c="#ffd23f", edgecolor="#222222", lw=.4, zorder=5)
    ax.set_aspect("equal"); ax.set_xlim(-20, 17); ax.set_ylim(-31, 6); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_visible(True); sp.set_color("#9a9a9a"); sp.set_linewidth(0.7)
    ax.text(0.0, 1.0, f"{lab}.", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
    ip = pr(HSI.loc[hs, ["x", "y", "z"]].values.astype(float))[0]
    ip = pr(HSI.loc[hs, ["x", "y", "z"]].values.astype(float))[0]
    rc = "#f08a24" if HSI.loc[hs, "zone"].startswith("S1") else "#3a9e5c"
    for L in FT[HSI.loc[hs, "zone"]]:
        k = (L[:, 0] > -20) & (L[:, 0] < 17) & (L[:, 1] > -31) & (L[:, 1] < 6)
        if k.sum() > 1: ax.plot(L[k, 0], L[k, 1], c=rc, lw=1.6, ls=(0, (5, 2)), alpha=.45, zorder=1.6)
    ax.scatter(*ip, s=45, facecolor=rc, edgecolor="white", lw=1.0, zorder=6)
    iv = HSI.loc[hs, "interval"]; ax.set_title(f"{hs}: {HSI.loc[hs, 'zone']} ({len(X)} events)", fontsize=7.6)
    if lab == "a": ax.plot([-19, -14], [-29.5, -29.5], c="k", lw=1.1); ax.text(-16.5, -29.0, "5 m", ha="center", va="bottom", fontsize=6)
sm = plt.cm.ScalarMappable(cmap=DCMAP, norm=plt.Normalize(-DMAX, DMAX)); sm.set_array([])
cb = fig.colorbar(sm, ax=axs, shrink=0.45, pad=0.01, aspect=25)
cb.set_label("change in link connectivity ΔC (" + ("Barker, log D" if MODEL == "barker" else "Theis, −log S") + ")", fontsize=6.8); cb.ax.tick_params(labelsize=6.5)
h = [plt.Line2D([], [], ls="", marker="o", ms=3, c="#c2185b"), plt.Line2D([], [], ls="", marker="o", ms=6, mfc="#f08a24", mec="white"), plt.Line2D([], [], ls="", marker="o", ms=6, mfc="#3a9e5c", mec="white"), plt.Line2D([], [], c="#f08a24", lw=1.6, ls=(0, (5, 2)), alpha=.45), plt.Line2D([], [], c="#3a9e5c", lw=1.6, ls=(0, (5, 2)), alpha=.45), plt.Line2D([], [], ls="", marker="*", ms=7, mfc="#ffd23f", mec="#222222")]
h += [plt.Line2D([], [], c="#4a4a4a", lw=LW(v/DMAX), solid_capstyle="round") for v in (0.2, 0.5, 0.8)]
leg = fig.legend(h, ["seismic events", "stimulated S1 fault patch", "stimulated S3 fault patch", "targeted S1 fault", "targeted S3 fault", "cross-hole test sources", "link width |ΔC| = 0.2", "link width |ΔC| = 0.5", "link width |ΔC| = 0.8"], fontsize=6.5, loc="center left", ncol=3, frameon=True, fancybox=False, edgecolor="0.8")
fig.canvas.draw(); fig.set_layout_engine("none")
b3, b4, b5 = axs[3].get_position(), axs[4].get_position(), axs[5].get_position()
H = 0.24; H2, W2 = 1.07*H, 1.07*b3.width; axo.set_position([b3.x1 - 0.03 - W2, b3.y0 - H2 - 0.012, W2, H2]); axo.set_anchor("E")
leg.set_bbox_to_anchor((b3.x1 + 0.005, b3.y0 + 0.018 - H/2), transform=fig.transFigure)
fig.savefig(f"figS_connectivity_seismicity_{MODEL}.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig(f"figS_connectivity_seismicity_{MODEL}.pdf", bbox_inches="tight", pad_inches=0.03)
