"""Two maps, same extent and background (events within +-3 m of the view plane, interval rings by db):
a. links that responded before AND after stimulation (FLD3 'both' with paired fits), coloured by dlog S_app
b. new couplings (FLD3 'gained': no response before, response after) and lost couplings
Data: data/cri_paired_D.csv (36 paired links), dfnhm FLD3 pairs.csv (class_3), aperture_all_intervals.csv."""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D as L
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load
OUT = "/home/claude/audited/figures_out/new_connections_kinematics_5"; assert not os.path.exists(OUT + ".png")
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
from matplotlib.colors import LogNorm
K = pd.read_csv("/home/claude/audited/dfnhm/examples/out/fld3_gained_kin/gained_kinematics.csv"); K = K[K.source.str[:4] != K.obs.str[:4]]   # cross-borehole only
LW = lambda v: 0.7 if not (np.isfinite(v) and v > 0) else 0.7 + 4.3 * float(np.clip((np.log10(v) - np.log10(3e-4)) / (np.log10(0.1) - np.log10(3e-4)), 0, 1))
RAMP = LinearSegmentedColormap.from_list("r", ["#f6c9bd", "#e8826b", "#d1452f", "#8f1d0e", "#4a0a03"])
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.4, 5.0), layout="constrained")
spec = ((ax, "t_det_s", LogNorm(30, 1e5), "a.  New connections: detection time (colour), Δp/Q (width)", "time to a sustained response > 3σ noise (s)", True),
        (bx, "dpQ600", LogNorm(3e-4, 0.1), "b.  New connections: response at 600 s", "Δp/Q at 600 s (kPa per mL/min)", False))
for a_, col, nrm, ttl, lab, rev in spec:
    base(a_, ttl); cm = plt.get_cmap("seismic") if rev else RAMP   # a: seismic (Bernard), blue = fast, red = slow
    for _, r in K.sort_values(col, ascending=not rev).iterrows():
        p, q = seg(r); v = r[col]
        if not np.isfinite(v) or v <= 0:
            a_.plot([p[0], q[0]], [p[1], q[1]], c="#9a9a9a", lw=1.2, ls=(0, (2, 1.5)), zorder=2); continue
        lw = LW(r["dpQ600"]) if rev else 2.0
        if rev: a_.plot([p[0], q[0]], [p[1], q[1]], c="#7a7a7a", lw=lw + 0.9, solid_capstyle="round", zorder=1.9)   # outline: keeps mid-scale (white) lines visible
        a_.plot([p[0], q[0]], [p[1], q[1]], c=cm(nrm(v)), lw=lw, solid_capstyle="round", zorder=2)
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cm, norm=nrm), ax=a_, orientation="horizontal", shrink=0.75, pad=0.02, aspect=28)
    cb.set_label(lab + (" — blue = faster, red = slower" if rev else " — darker = stronger"), fontsize=6.3); cb.ax.tick_params(labelsize=6)
bx.legend([L([], [], c="#9a9a9a", lw=1.2, ls=(0, (2, 1.5)))], ["no response yet at 600 s"], loc="upper right", fontsize=6, frameon=False)
ax.legend([L([], [], c="#555555", lw=LW(v)) for v in (0, 1e-3, 1e-2, 0.07)], ["≤ 0 (none yet)", "0.001", "0.01", "0.07"], title="width: Δp/Q at 600 s\n(kPa per mL/min)", title_fontsize=6, loc="upper right", fontsize=6, frameon=False)
evh = [L([], [], ls="", marker="o", ms=3.5, mfc=HSC[h][0], mec="none") for h in HSC]
fig.legend(evh, [f"{HSC[h][1]}: {int((keep & (cat.hs.values == h)).sum())}" for h in HSC], loc="outside lower center", ncol=6, fontsize=6, frameon=False,
           title=f"events within ±{SLAB:.0f} m of the view plane", title_fontsize=6.3, handletextpad=0.1, columnspacing=0.8)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf", dpi=300); print("ok")
