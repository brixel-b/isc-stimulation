"""Two maps, same extent and background (events within +-3 m of the view plane, interval rings by db):
a. links that responded before AND after stimulation (FLD3 'both' with paired fits), coloured by dlog S_app
b. new couplings (FLD3 'gained': no response before, response after) and lost couplings
Data: data/cri_paired_D.csv (36 paired links), dfnhm FLD3 pairs.csv (class_3), aperture_all_intervals.csv."""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D as L
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load
OUT = "/home/claude/audited/figures_out/connections_two_maps_3"; assert not os.path.exists(OUT + ".png")
SLAB = 3.0; INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
BH = ("INJ1", "INJ2", "PRP1", "PRP2", "PRP3")
P0 = np.vstack([v for k, v in bh.items() if k in BH]); c0 = P0.mean(0); _, _, Vt = np.linalg.svd(P0 - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
cat = pd.read_csv("data/seismic_catalogue_viewer.csv").dropna(subset=["MA"]); X = cat[["x", "y", "z"]].values.astype(float)
pairs = pd.read_csv("data/cri_paired_D.csv"); pairs = pairs[pairs.source.str[:4] != pairs.obs.str[:4]].reset_index(drop=True); pairs["dlogS"] = np.log10(pairs.S1 / pairs.S0)
G = pd.read_csv("/home/claude/audited/dfnhm/examples/out/fld3/pairs.csv"); G = G[G.source.str[:4] != G.obs.str[:4]]   # cross-borehole only
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); A["sig"] = A.dlogk.abs() >= 2 * A.se_d
C_OPEN, C_CLOSE, C_NS, C_GAIN, C_LOST = "#1b9e77", "#d95f02", "#9a9a9a", "#d1452f", "#8e44ad"
SCM = LinearSegmentedColormap.from_list("dS", ["#0b3b7a", "#3a86d6", "#a9cdf0", "#ececec", "#e6b98a", "#b5782e", "#6b3d0f"]); snrm = TwoSlopeNorm(0, -1.0, 1.0)
HSC = {"HS4": ("#8073ac", "HS4 (S3.1)"), "HS5": ("#542788", "HS5 (S3.2)"), "HS1": ("#f1b6da", "HS1 (S1.3)"), "HS2": ("#de77ae", "HS2 (S1.2)"),
       "HS3": ("#c51b7d", "HS3 (S1.1)"), "HS8": ("#8e0152", "HS8 (S1.0)")}
E = pr(X); keep = np.abs((X - c0) @ Vt[2]) < SLAB; XL, YL = (-17, 13), (-27, 9)
coll = np.array([v[0] for kk, v in bh.items() if kk in BH]).mean(0); polys = []
for t in tun:
    if np.min(np.linalg.norm(t["v"] - coll, axis=1)) > 12 or np.ptp(t["v"][:, 2]) > 10 and t["v"][:, 2].mean() > 40: continue
    p = pr(t["v"]); polys += [p[[a_, b_, c_]] for a_, b_, c_ in zip(t["i"], t["j"], t["k"])]
RS = lambda db: 18 + 1.6 * abs(db)
def base(ax, title):
    ax.add_collection(PolyCollection(polys, facecolor="#e4e4e4", edgecolor="none", zorder=0))
    for kk, v in bh.items():
        if kk not in BH: continue
        p = pr(v); ax.plot(p[:, 0], p[:, 1], c="#c8c8c8", lw=0.9, zorder=1); ax.text(p[-1, 0], p[-1, 1] - 1.0, kk, ha="center", va="top", fontsize=6.3, color="#7a7a7a")
    for hs in ("HS4", "HS5", "HS8", "HS1", "HS2", "HS3"):
        m = keep & (cat.hs.values == hs); ax.scatter(E[m, 0], E[m, 1], s=2.0, c=HSC[hs][0], alpha=.45, lw=0, zorder=1.3, rasterized=True)
    for iv, r in A.reindex(A.db_um.abs().sort_values(ascending=False).index).iterrows():
        p = pr(M.loc[iv].values)[0]; cc = (C_OPEN if r.db_um > 0 else C_CLOSE) if r.sig else C_NS
        ax.scatter(*p, s=RS(r.db_um), facecolor="none", edgecolor=cc, lw=1.2 if r.sig else 0.7, ls="-" if (r.db_um > 0 or not r.sig) else (0, (2, 1.2)), zorder=3)
    mp = pr(M.values); ax.scatter(mp[:, 0], mp[:, 1], s=7, c="white", edgecolor="#555555", lw=.5, zorder=3.5)
    ax.set_aspect("equal"); ax.set_xlim(*XL); ax.set_ylim(*YL); ax.axis("off"); ax.set_title(title, loc="left", fontsize=8.5)
    ax.plot([-16, -11], [-26, -26], c="k", lw=1.1); ax.text(-13.5, -25.5, "5 m", ha="center", va="bottom", fontsize=6.3)
seg = lambda r: (pr(M.loc[r.source].values)[0], pr(M.loc[r.obs].values)[0])
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.4, 5.0), layout="constrained")
base(ax, f"a.  Existing connections (n = {len(pairs)})")
for i in pairs.dlogS.abs().sort_values().index:
    r = pairs.loc[i]; a_, b_ = seg(r); ax.plot([a_[0], b_[0]], [a_[1], b_[1]], c=SCM(snrm(r.dlogS)), lw=0.6 + 3.0 * min(abs(r.dlogS), 1.0), alpha=.95, solid_capstyle="round", zorder=2)
gn, lo = G[G.class_3 == "gained"], G[G.class_3 == "lost"]
base(bx, f"b.  New connections (n = {len(gn)})")
for _, r in gn.iterrows():
    a_, b_ = seg(r); bx.plot([a_[0], b_[0]], [a_[1], b_[1]], c=C_GAIN, lw=1.6, alpha=.9, solid_capstyle="round", zorder=2)
for _, r in lo.iterrows():
    a_, b_ = seg(r); bx.plot([a_[0], b_[0]], [a_[1], b_[1]], c=C_LOST, lw=1.4, ls=(0, (3, 1.5)), zorder=2)
bx.legend([L([], [], c=C_GAIN, lw=1.6), L([], [], c=C_LOST, lw=1.4, ls=(0, (3, 1.5))), L([], [], ls="", marker="o", ms=np.sqrt(RS(50)), mfc="none", mec=C_OPEN, mew=1.2),
           L([], [], ls="", marker="o", ms=np.sqrt(RS(30)), mfc="none", mec=C_CLOSE, mew=1.2), L([], [], ls="", marker="o", ms=np.sqrt(RS(5)), mfc="none", mec=C_NS, mew=.7)],
          [f"new connection ({len(gn)})", f"lost connection ({len(lo)})", "interval opened", "interval closed", "Δb n.s."], title="ring area ∝ |Δb|", title_fontsize=6,
          loc="upper right", fontsize=6, frameon=False, handletextpad=0.4, borderaxespad=0)
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=SCM, norm=snrm), ax=ax, orientation="horizontal", shrink=0.7, pad=0.02, aspect=28)
cb.set_ticks([-1, -0.5, 0, 0.5, 1]); cb.set_label(r"link Δlog $S_{app}$ (blue: faster pressure transfer)", fontsize=6.5); cb.ax.tick_params(labelsize=6)
evh = [L([], [], ls="", marker="o", ms=3.5, mfc=HSC[h][0], mec="none") for h in HSC]
fig.legend(evh, [f"{HSC[h][1]}: {int((keep & (cat.hs.values == h)).sum())}" for h in HSC], loc="outside lower center", ncol=6, fontsize=6, frameon=False,
           title=f"events within ±{SLAB:.0f} m of the view plane", title_fontsize=6.3, handletextpad=0.1, columnspacing=0.8)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf", dpi=300); print("ok", len(gn), len(lo))
