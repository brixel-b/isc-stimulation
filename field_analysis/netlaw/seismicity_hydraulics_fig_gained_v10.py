"""v10 = v9 with panel b extended downwards (ylim from -0.72) so the legend sits below all points. v9 = v8 with the panel-b legend moved to the lower right, clear of the points. v8 (26 Dec 2026, Bernard 00:46): response changes from the ADOPTED CS paired estimates, input amendment 1
(audit/inputs_amend1/cs_a1_quick.csv; point estimates, no bootstrap): the pre-registered 19 usable pairs from 4 sources
(shape SAME or SIMILAR). Check before use: the CS mixed model refitted on this table reproduces the quoted values exactly
(T +0.324 KR p 0.0086, D +0.521 p 0.028, S -0.134 p 0.38; audit/cs_all22_sensitivity_20261222.R). Panel b now removes source effects and
log r only: pre-stimulation D is not available for all 19 pairs (missing for 4 in cri_paired_D_v12 and 6 in out/xr), so log D0 is dropped
from the covariates (stated on the panel). Everything else as v7.
v7 = v6 with legends moved off the data (b: lower left, framed; n moved to the panel title line; c: upper left). v6 (26 Dec 2026, Bernard 00:28): updated inputs, wording and style; descriptive.
Changes from v5: (1) aperture change from the ADOPTED equal-compliance pulse refit (dfnhm/examples/out/pr/intervals.csv, dlogT_refit;
Bernard 22 Dec), Δb = b0 (10^(Δlog T/3) - 1) with b0 from data/aperture_all_intervals.csv; uncertainty = pre and post half-ranges of
log tau combined in quadrature; 'significant' if |Δlog T| >= 2 sigma; PRP2-1 has no refit value and is left out. (2) pair changes from
data/cri_paired_D_v12.csv (Theis D, T, S of the v12 paired fits); panel b uses the usable pairs (as PERC3 R4), the 13 other pairs have no v12 fit
(v5 used 36 pairs from the older cri_paired_D.csv: Δlog S slope -0.28, p = 0.006). (3) added cross-hole responses from out/fld3_a1/pairs.csv (amendment-1 classification). (4) wording:
"cross-hole pressure response" (not link / coupling), "added response", "inter-well connectivity". (5) isc_style (ST.save layout
check, PNG only). Original v5 notes follow.
Seismicity vs hydraulic change at network (link) and local (interval) scale.
a. map: all stimulation events (density), links coloured by Δlog S_app, interval rings by Δb
b. added-variable plot: Δlog S and Δlog T of each link vs corridor seismicity (events within W of the link), source fixed effects + log D0 + log r removed
c. local aperture change vs number of events within W of the interval"""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D as L
from scipy import stats
sys.path.insert(0, "/home/claude/audited/isc_in/src/scripts"); from gts_geom import load   # run from isc_in/src
sys.path.insert(0, "/home/claude/audited/dfnhm/examples/field_analysis"); import isc_style as ST
W = 3.0
STYLE = sys.argv[1] if len(sys.argv) > 1 else "density"   # density | dots
SLAB = float(sys.argv[2]) if len(sys.argv) > 2 else np.inf
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
BH = ("INJ1", "INJ2", "PRP1", "PRP2", "PRP3")
P0 = np.vstack([v for k, v in bh.items() if k in BH]); c0 = P0.mean(0); _, _, Vt = np.linalg.svd(P0 - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
cat = pd.read_csv("data/seismic_catalogue_viewer.csv").dropna(subset=["MA"]); X = cat[["x", "y", "z"]].values.astype(float)
PALL = pd.read_csv("/home/claude/audited/audit/inputs_amend1/cs_a1_quick.csv"); PALL["usable"] = PALL["shape"].isin(["SAME", "SIMILAR"]); pairs = PALL.copy()
pass   # CS table already holds dlogD, dlogT, dlogS
def corridor_n(a, b):
    A, B = M.loc[a, ["x","y","z"]].values.astype(float), M.loc[b, ["x","y","z"]].values.astype(float); v = B - A
    s = np.clip((X - A) @ v/(v @ v), 0, 1); return int((np.linalg.norm(X - (A + s[:, None]*v), axis=1) < W).sum())
pairs["N"] = [corridor_n(a, b) for a, b in zip(pairs.source, pairs.obs)]
PALL = pairs.copy(); pairs = pairs[pairs.usable.astype(bool)].reset_index(drop=True)
pairs["lgN"] = np.log10(1 + pairs.N); pairs["lgr"] = np.log10(pairs.r)
def resid(P, col):
    Z = np.c_[np.ones(len(P)), P[["lgr"]].values, pd.get_dummies(P.source, drop_first=True).astype(float).values]
    b, *_ = np.linalg.lstsq(Z, P[col].values, rcond=None); return P[col].values - Z @ b, Z.shape[1]
xr, k = resid(pairs, "lgN")
def avplot(P):
    P = P.copy(); P["lgN"] = np.log10(1 + P.N); P["lgD0"] = np.log10(P.D0); P["lgr"] = np.log10(P.r); xr_, k_ = resid(P, "lgN"); out = {}
    for y in ("dlogS", "dlogT"):
        yr, _ = resid(P, y); b = (xr_ @ yr)/(xr_ @ xr_); e = yr - b*xr_; dof = len(yr) - k_ - 1; se = np.sqrt((e @ e)/dof/(xr_ @ xr_)); out[y] = (round(b, 3), round(2*stats.t.sf(abs(b/se), dof), 4))
    return out
AV = {}
for y in ("dlogS", "dlogT"):
    yr, _ = resid(pairs, y); b = (xr @ yr)/(xr @ xr); e = yr - b*xr; dof = len(yr) - k - 1
    se = np.sqrt((e @ e)/dof/(xr @ xr)); AV[y] = (yr, b, 2*stats.t.sf(abs(b/se), dof))
# interval-scale seismicity
A0 = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); H = pd.read_csv("data/hs_injection.csv").set_index("interval")
RF = pd.read_csv("/home/claude/audited/dfnhm/examples/out/pr/intervals.csv", index_col=0)
A = A0[["b0_um", "stimulated"]].join(RF[["dlogT_refit", "pre_logtau_rng", "post_logtau_rng"]], how="inner").dropna(subset=["dlogT_refit"])
A["dlogk"] = A.dlogT_refit; A["se_d"] = np.sqrt((A.pre_logtau_rng.fillna(0)/2)**2 + (A.post_logtau_rng.fillna(0)/2)**2)
A["db_um"] = A.b0_um*(10**(A.dlogk/3) - 1); print("intervals:", len(A), "missing refit:", sorted(set(A0.index) - set(A.index)))
A["N"] = [int((np.linalg.norm(X - M.loc[iv, ["x","y","z"]].values.astype(float), axis=1) < W).sum()) for iv in A.index]
A["sig"] = A.dlogk.abs() >= 2*A.se_d
rho_l, p_l = stats.spearmanr(np.log10(1 + A.N), A.db_um)
C_OPEN, C_CLOSE, C_NS = "#1b9e77", "#d95f02", "#9a9a9a"
SCM = LinearSegmentedColormap.from_list("dS", ["#0b3b7a", "#3a86d6", "#a9cdf0", "#ececec", "#e6b98a", "#b5782e", "#6b3d0f"])
snrm = TwoSlopeNorm(0, -1.0, 1.0)

fig = plt.figure(figsize=(7.4, 4.6), layout="constrained")
gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.0])
ax = fig.add_subplot(gs[:, 0]); bx = fig.add_subplot(gs[0, 1]); cx = fig.add_subplot(gs[1, 1])
# ---- a. map
coll = np.array([v[0] for kk, v in bh.items() if kk in BH]).mean(0); polys = []
for t in tun:
    if np.min(np.linalg.norm(t["v"] - coll, axis=1)) > 12 or np.ptp(t["v"][:, 2]) > 10 and t["v"][:, 2].mean() > 40: continue
    p = pr(t["v"]); polys += [p[[a_, b_, c_]] for a_, b_, c_ in zip(t["i"], t["j"], t["k"])]
ax.add_collection(PolyCollection(polys, facecolor="#e4e4e4", edgecolor="none", zorder=0))
for kk, v in bh.items():
    if kk not in BH: continue
    p = pr(v); ax.plot(p[:, 0], p[:, 1], c="#c8c8c8", lw=0.9, zorder=1)
    ax.text(p[-1, 0], p[-1, 1] - 1.0, kk, ha="center", va="top", fontsize=6.3, color="#7a7a7a")
E = pr(X); XL, YL = (-17, 19), (-27, 9)
if STYLE == "density":
    hb = ax.hexbin(E[:, 0], E[:, 1], gridsize=(38, 46), extent=(*XL, *YL), bins="log", mincnt=1, cmap=LinearSegmentedColormap.from_list("ev", ["#e9d9f0", "#a774bb", "#4a1463"]),
                   linewidths=0, alpha=0.9, zorder=1.2)
else:
    dn = np.abs((X - c0) @ Vt[2]); keep = dn < SLAB
    HSC = {"HS4": ("#8073ac", "HS4 (S3.1)"), "HS5": ("#542788", "HS5 (S3.2)"), "HS1": ("#f1b6da", "HS1 (S1.3)"), "HS2": ("#de77ae", "HS2 (S1.2)"),
           "HS3": ("#c51b7d", "HS3 (S1.1)"), "HS8": ("#8e0152", "HS8 (S1.0)")}
    evh = []
    for hs in ("HS4", "HS5", "HS8", "HS1", "HS2", "HS3"):
        m = keep & (cat.hs.values == hs)
        ax.scatter(E[m, 0], E[m, 1], s=2.2, c=HSC[hs][0], alpha=.55, lw=0, zorder=1.3, rasterized=True)
        evh.append((L([], [], ls="", marker="o", ms=3.5, mfc=HSC[hs][0], mec="none"), f"{HSC[hs][1]}: {m.sum()}"))
    print(f"slab {SLAB} m keeps {keep.sum()} of {len(keep)} events")
order = pairs.dlogS.abs().sort_values().index
for i in order:
    r = pairs.loc[i]; a_, b_ = pr(M.loc[r.source].values)[0], pr(M.loc[r.obs].values)[0]
    ax.plot([a_[0], b_[0]], [a_[1], b_[1]], c=SCM(snrm(r.dlogS)), lw=0.6 + 3.0*min(abs(r.dlogS), 1.0), alpha=.95, solid_capstyle="round", zorder=2)
RS = lambda db: 18 + 1.6*abs(db)
for iv, r in A.reindex(A.db_um.abs().sort_values(ascending=False).index).iterrows():
    p = pr(M.loc[iv].values)[0]; cc = (C_OPEN if r.db_um > 0 else C_CLOSE) if r.sig else C_NS
    ax.scatter(*p, s=RS(r.db_um), facecolor="none", edgecolor=cc, lw=1.2 if r.sig else 0.7, ls="-" if (r.db_um > 0 or not r.sig) else (0, (2, 1.2)), zorder=3)
G = pd.read_csv("/home/claude/audited/dfnhm/examples/out/fld3_a1/pairs.csv"); G = G[G.class_3 == "gained"]
for _, r in G.iterrows():
    a_, b_ = pr(M.loc[r.source].values)[0], pr(M.loc[r.obs].values)[0]
    ax.plot([a_[0], b_[0]], [a_[1], b_[1]], c="#111111", lw=1.0, ls=(0, (3, 1.6)), zorder=2.6)
print("gained drawn:", len(G))
mp = pr(M.values); ax.scatter(mp[:, 0], mp[:, 1], s=7, c="white", edgecolor="#555555", lw=.5, zorder=3.5)
ax.set_aspect("equal"); ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([]); ax.set_yticks([]); ax.axis("off")
ax.plot([-16, -11], [-26, -26], c="k", lw=1.1); ax.text(-13.5, -25.5, "5 m", ha="center", va="bottom", fontsize=6.3)
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=SCM, norm=snrm), ax=ax, orientation="horizontal", shrink=0.55, pad=(0.01 if STYLE == "density" else 0.07), aspect=30)
cb.set_ticks([-1, -0.5, 0, 0.5, 1]); cb.set_label(r"response Δlog $S_{app}$ (blue: faster pressure transfer)", fontsize=6.3); cb.ax.tick_params(labelsize=6)
if STYLE == "density":
    cb2 = fig.colorbar(hb, ax=ax, orientation="horizontal", shrink=0.55, pad=0.005, aspect=30)
    cb2.set_label("seismic events per cell, all six stimulations", fontsize=6.3); cb2.ax.tick_params(labelsize=6)
else:
    lg = ax.legend([h for h, _ in evh], [t for _, t in evh], loc="upper center", bbox_to_anchor=(0.5, -0.025), fontsize=5.6, frameon=False, ncol=3, columnspacing=0.8, handletextpad=0.1,
                   title=("all events (projected)" if not np.isfinite(SLAB) else f"events within ±{SLAB:.0f} m of view plane"), title_fontsize=5.8, borderaxespad=0, labelspacing=0.3)
    ax.add_artist(lg)
from matplotlib.lines import Line2D as L
ax.legend([L([], [], ls="", marker="o", ms=np.sqrt(RS(50)), mfc="none", mec=C_OPEN, mew=1.2), L([], [], ls="", marker="o", ms=np.sqrt(RS(30)), mfc="none", mec=C_CLOSE, mew=1.2, ),
           L([], [], ls="", marker="o", ms=np.sqrt(RS(5)), mfc="none", mec=C_NS, mew=.7), L([], [], c="#3a86d6", lw=2.0), L([], [], c="#111111", lw=1.0, ls=(0, (3, 1.6)))], ["interval opened", "closed", "Δb n.s.", "response before & after", "added response\n(none before)"],
          loc="upper right", bbox_to_anchor=(1.04, 1.0), fontsize=5.8, frameon=False, title="ring area ∝ |Δb|", title_fontsize=6, handletextpad=0.3, borderaxespad=0)
# ---- b. network scale
for y, c, lab in (("dlogT", "#9a9a9a", r"Δlog $T$"), ("dlogS", "#1f5fc9", r"Δlog $S_{app}$")):
    yr, b, p = AV[y]; bx.scatter(xr, yr, s=14, c=c, edgecolor="white", lw=0.4, zorder=3 if y == "dlogS" else 2, label=f"{lab}: slope {b:+.2f}, p = {p:.3f}")
    xx = np.linspace(xr.min(), xr.max(), 2); bx.plot(xx, b*xx, c=c, lw=1.2 if y == "dlogS" else 0.9, ls="-" if p < 0.05 else (0, (3, 2)), zorder=4)
bx.axhline(0, c="0.75", lw=0.6); bx.axvline(0, c="0.75", lw=0.6); bx.set_ylim(-0.72, None)
bx.set_xlabel(f"path-proximal event count, log(1+N) within {W:.0f} m of the\nsource–receiver line (residual after source and log r)", fontsize=7)
bx.set_ylabel("change in response (residual)"); bx.legend(fontsize=6, frameon=True, framealpha=0.9, facecolor="white", edgecolor="0.85", fancybox=False, loc="lower right", handletextpad=0.2)
bx.text(1.0, 1.02, f"inter-well scale: {len(pairs)} pairs from {pairs.source.nunique()} sources (CS, amendment 1)", transform=bx.transAxes, fontsize=6, color=INK2, ha="right", va="bottom")
# ---- c. local scale
cx.axhline(0, c="0.75", lw=0.6)
# 1-sigma uncertainty of db from the pulse-test uncertainty of dlog k (se_d): db = b0 (10^(dlogk/3) - 1)
A["db_lo"] = A.b0_um*(10**((A.dlogk - A.se_d)/3) - 1); A["db_hi"] = A.b0_um*(10**((A.dlogk + A.se_d)/3) - 1)
for iv, r in A.iterrows():
    cx.errorbar(np.log10(1 + r.N), r.db_um, yerr=[[r.db_um - r.db_lo], [r.db_hi - r.db_um]], fmt="none", ecolor="0.6", elinewidth=0.6, capsize=1.5, zorder=2)
for iv, r in A.iterrows():
    mk = ("D" if H.loc[iv, "shear_zone"].startswith("S3") else "o") if r.stimulated else "s"
    cc = (C_OPEN if r.db_um > 0 else C_CLOSE) if r.sig else C_NS
    cx.scatter(np.log10(1 + r.N), r.db_um, marker=mk, s=26, c=cc, edgecolor=INK if r.stimulated else "white", lw=0.5, zorder=3)
for iv, (dx, dy) in {k_: v_ for k_, v_ in {"inj1p4": (-26, 5), "prp2p2": (5, -2), "prp1p2": (6, -6), "inj2p5": (-32, -9), "prp1p1": (5, 2)}.items() if k_ in A.index}.items():
    cx.annotate(iv, (np.log10(1 + A.loc[iv, "N"]), A.loc[iv, "db_um"]), xytext=(dx, dy), textcoords="offset points", fontsize=5.6, color="0.35")
cx.set_xlabel(f"events within {W:.0f} m of the interval, log(1+N)", fontsize=7); cx.set_ylabel("aperture change Δb (µm, ±1σ)\nadopted refit")
cx.text(0.98, 0.97, f"local scale: ρ = {rho_l:.2f}, p = {p_l:.2f} (n = {len(A)})", transform=cx.transAxes, ha="right", va="top", fontsize=6, color=INK2)
cx.legend([L([], [], ls="", marker="o", ms=5, mfc="0.8", mec=INK, mew=.5), L([], [], ls="", marker="D", ms=4.5, mfc="0.8", mec=INK, mew=.5), L([], [], ls="", marker="s", ms=5, mfc="0.8", mec="0.6", mew=.5)],
          ["injected S1", "injected S3", "not injected"], fontsize=6, frameon=True, fancybox=False, edgecolor="0.8", loc="upper left", handletextpad=0.2)
for a_, l in ((ax, "a"), (bx, "b"), (cx, "c")):
    a_.set_title(l + ".", loc="left", fontweight="bold")
    if a_ is not ax:
        for sp in ("top", "right"): a_.spines[sp].set_visible(False)
SUF = "" if STYLE == "density" else "_dots"
OUT = f"/home/claude/audited/figures_out/figS_seismicity_hydraulics{SUF}_gained_10"; ST.save(fig, OUT)
print({y: (round(v[1], 3), round(v[2], 4)) for y, v in AV.items()}, "local", round(rho_l, 2), round(p_l, 3))

