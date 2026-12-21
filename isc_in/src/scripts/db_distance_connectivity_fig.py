"""Aperture change vs distance to injection, combined with interval connectivity change (mean ΔlogD of its links)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.stats import spearmanr
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)
N = pd.read_csv("data/aperture_connectivity_nodes.csv", index_col=0)
M = pd.read_csv("data/interval_midpoints.csv", index_col=0); P = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
H = pd.read_csv("data/hs_injection.csv").set_index("interval")
A["dist"] = [np.linalg.norm(P[["x","y","z"]].values.astype(float) - M.loc[iv, ["x","y","z"]].values.astype(float), axis=1).min() for iv in A.index]
st_ = A.stimulated.astype(bool)
JIT = {"inj1p1": -0.45, "inj1p2": 0.15, "inj1p3": -0.15, "inj1p4": 0.45, "inj1p5": -0.3, "inj2p1": 0.3}   # cosmetic offsets only
A.loc[st_, "dist"] = [JIT.get(iv, 0.0) for iv in A.index[st_]]
A = A.join(N[["mean_dlogD", "n_pairs", "n_new", "n_lost"]])
A["sig"] = A.dlogk.abs() >= 2*A.se_d
C_OPEN, C_CLOSE, C_NS = "#1b9e77", "#d95f02", "#9a9a9a"
DCM = LinearSegmentedColormap.from_list("dD", ["#8c4a0b", "#e0a060", "#ececec", "#7fb0e6", "#0b3b7a"])
nrm = TwoSlopeNorm(0, -1.1, 1.1)
mk = lambda iv: ("D" if H.loc[iv, "shear_zone"].startswith("S3") else "o") if A.loc[iv, "stimulated"] else "s"
SZ = lambda n: 22 + 18*n

fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.0), layout="constrained")
# a. Δb vs distance, fill = mean ΔlogD of its links, size = new links
a = ax[0]; a.axhline(0, c="0.7", lw=0.6); a.axvspan(-0.8, 0.8, color="#deebfa", lw=0, zorder=0)
for iv, r in A.iterrows():
    has = np.isfinite(r.mean_dlogD)
    a.scatter(r.dist, r.db_um, marker=mk(iv), s=SZ(r.n_new), c=[DCM(nrm(r.mean_dlogD))] if has else "white",
              edgecolor=INK if has else "0.5", lw=0.5 if has else 0.8, ls="-" if has else (0, (1.5, 1)), zorder=3)
OFF = {"prp2p1": (-34, -3), "prp1p1": (6, -6), "inj2p5": (6, 2), "prp1p2": (-30, -6), "prp2p2": (6, 2), "prp3p1": (6, 3), "inj2p3": (6, -7)}
for iv, (dx, dy) in OFF.items():
    a.annotate(iv, (A.loc[iv, "dist"], A.loc[iv, "db_um"]), xytext=(dx, dy), textcoords="offset points", fontsize=5.6, color="0.35")
a.set_xlabel("distance to nearest injection interval (m)"); a.set_ylabel("aperture change Δb (µm)"); a.set_xlim(-1, 17); a.set_ylim(-45, 145)
a.text(1.1, 138, "← injection intervals (distance 0)", fontsize=6, ha="left", va="center", color="#1f5fc9")
sm = plt.cm.ScalarMappable(cmap=DCM, norm=nrm); sm.set_array([])
cb = fig.colorbar(sm, ax=a, shrink=0.85, pad=0.01, aspect=22)
cb.set_label("mean Δlog D of the interval's links\n(= −Δlog $t_c$; blue = faster response)", fontsize=6.5); cb.ax.tick_params(labelsize=6.5)
# b. mean ΔlogD vs distance, colour = sign of Δb
b = ax[1]; b.axhline(0, c="0.7", lw=0.6); b.axvspan(-0.8, 0.8, color="#deebfa", lw=0, zorder=0)
B = A[np.isfinite(A.mean_dlogD)]
for iv, r in B.iterrows():
    cc = (C_OPEN if r.db_um > 0 else C_CLOSE) if r.sig else C_NS
    b.scatter(r.dist, r.mean_dlogD, marker=mk(iv), s=10 + 2.0*abs(r.db_um), c=cc, alpha=.85, edgecolor="white", lw=0.5, zorder=3)
    if r.n_pairs <= 1: b.scatter(r.dist, r.mean_dlogD, marker="x", s=10, c=INK, lw=0.6, zorder=4)
for iv, (dx, dy) in {"prp1p1": (5, -8), "inj2p5": (5, 3), "prp1p2": (-30, 5), "inj2p1": (6, -2), "inj1p2": (6, -2)}.items():
    b.annotate(iv, (B.loc[iv, "dist"], B.loc[iv, "mean_dlogD"]), xytext=(dx, dy), textcoords="offset points", fontsize=5.6, color="0.35")
b.set_xlabel("distance to nearest injection interval (m)"); b.set_ylabel("mean Δlog D of the interval's links"); b.set_xlim(-1, 17); b.set_ylim(-0.6, 1.35)
rho, p = spearmanr(B.db_um, B.mean_dlogD)
cl = B[B.sig & (B.db_um < 0)]
b.text(0.98, 0.98, f"Δb vs Δlog D: ρ = {rho:.2f}, p = {p:.2f} (n = {len(B)})\nclosed intervals: Δlog D = +{cl.mean_dlogD.min():.2f} to +{cl.mean_dlogD.max():.2f}",
       transform=b.transAxes, ha="right", va="top", fontsize=6, color=INK2)
for x_, l in zip(ax, "ab"):
    x_.set_title(l + ".", loc="left", fontweight="bold")
    for sp in ("top", "right"): x_.spines[sp].set_visible(False)
L = plt.Line2D
sh = [L([], [], marker="o", ls="", ms=5, mfc="0.8", mec=INK, mew=.5), L([], [], marker="D", ls="", ms=4.5, mfc="0.8", mec=INK, mew=.5),
      L([], [], marker="s", ls="", ms=5, mfc="0.8", mec=INK, mew=.5)]
shl = ["injected, S1", "injected, S3", "not injected"]
ha = sh + [L([], [], marker="o", ls="", ms=np.sqrt(SZ(n)), mfc="0.85", mec=INK, mew=.5) for n in (0, 3, 6)] + [L([], [], marker="s", ls="", ms=5, mfc="w", mec="0.5", mew=.8)]
la = shl + ["0 new links", "3 new links", "6 new links", "no link in both\ncampaigns"]
a.legend(ha, la, loc="upper center", bbox_to_anchor=(0.62, -0.2), ncol=4, fontsize=6, frameon=False, columnspacing=0.9, handletextpad=0.3,
         title="symbol = interval type; size = new links; fill = Δlog D", title_fontsize=6)
hb = sh + [L([], [], marker="o", ls="", ms=6, mfc=c, mec="w") for c in (C_OPEN, C_CLOSE, C_NS)] + [L([], [], marker="x", ls="", ms=4, mec=INK, mew=.6)]
lb = shl + ["opened", "closed", "Δb not significant", "one link only"]
b.legend(hb, lb, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4, fontsize=6, frameon=False, columnspacing=0.9, handletextpad=0.3,
         title="colour = sign of Δb; size ∝ |Δb|", title_fontsize=6)
fig.savefig("figS_aperture_distance_connectivity.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_aperture_distance_connectivity.pdf", bbox_inches="tight")
print(A[["dist", "db_um", "sig", "mean_dlogD", "n_pairs", "n_new"]].round(2).sort_values("dist").to_string()); print("rho", rho, p)
