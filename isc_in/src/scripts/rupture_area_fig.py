import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
INK, INK2, BLUE = "#222222", "#6b6b6b", "#1f5fc9"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
R = pd.read_csv("data/hs_rupture_area.csv", index_col=0)
mk = lambda z: "D" if z.startswith("S3") else "o"
SZ = lambda A: 18 + 60*np.log10(1 + A)
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6), layout="constrained")
# a. k0 law, symbol size = ruptured area
a = ax[0]; xx = np.linspace(-17.6, -13.5, 50); a.plot(xx, -5.87 - 0.469*xx, c=INK, lw=0.9, zorder=1)
for hs, r in R.iterrows():
    a.scatter(r.logk0, r.dlogk, s=SZ(r.A_sum_1), marker=mk(r.zone), c=BLUE, alpha=.85, edgecolor=INK, lw=0.5, zorder=3)
    off = {"HS3": (7, 6), "HS1": (-40, -6), "HS2": (-38, -8), "HS4": (9, 4), "HS5": (9, -3), "HS8": (9, -3)}[hs]
    a.annotate(f"{hs}\n{r.A_sum_1:.1f} m²", (r.logk0, r.dlogk), xytext=off, textcoords="offset points", fontsize=5.6, color="0.35", va="center")
a.set_xlabel(r"initial log k$_0$ (m$^2$)"); a.set_ylabel(r"Δlog k at injection interval"); a.set_xlim(-17.6, -13.2); a.set_ylim(0.4, 2.6)
a.text(0.97, 0.97, "symbol size: seismic\nrupture area (Δσ = 1 MPa)", transform=a.transAxes, ha="right", va="top", fontsize=5.8, color=INK2)
# b. residual vs ruptured fraction
b = ax[1]; b.axhline(0, c="0.75", lw=0.6)
for hs, r in R.iterrows():
    lo, hi = r.rupt_frac_1*100, r.rupt_frac_0p1*100
    b.plot([lo, hi], [r.res_k]*2, c=BLUE, lw=1.0, alpha=.6)
    b.scatter(np.sqrt(lo*hi), r.res_k, s=26, marker=mk(r.zone), c=BLUE, edgecolor=INK, lw=0.5, zorder=3)
    b.annotate(hs, (hi, r.res_k), xytext=(3, 2), textcoords="offset points", fontsize=5.6, color="0.35")
b.set_xscale("log"); b.set_xlabel("seismically ruptured fraction of\nactivated area (%)"); b.set_ylabel(r"Δlog k residual from k$_0$ law")
rho, p = stats.spearmanr(R.rupt_frac_1, R.res_k)
b.text(0.03, 0.04, f"ρ = {rho:+.2f}, p = {p:.2f} (n = 6)\nbars: Δσ = 1–0.1 MPa", transform=b.transAxes, fontsize=5.8, color=INK2)
b.set_ylim(-0.25, 0.25)
# c. Δb vs MA max, colour = seismic share of deformation
c = ax[2]
for hs, r in R.iterrows():
    c.scatter(r.MA_max, r.db_um, s=26, marker=mk(r.zone), c=BLUE, edgecolor=INK, lw=0.5, zorder=3)
    c.annotate(f"{hs} ({100*r.seis_frac:.2g}%)", (r.MA_max, r.db_um), xytext=(4, 2), textcoords="offset points", fontsize=5.6, color="0.35")
c.set_xlabel(r"largest event, M$_A$"); c.set_ylabel("aperture change Δb (µm)"); c.set_ylim(30, 78); c.set_xlim(-3.7, -2.25)
rho, p = stats.spearmanr(R.MA_max, R.db_um)
c.text(0.03, 0.04, f"ρ = {rho:+.2f}, p = {p:.2f}\n(%): seismic share of total moment", transform=c.transAxes, fontsize=5.8, color=INK2)
from matplotlib.lines import Line2D as L
c.legend([L([], [], ls="", marker="o", ms=5, mfc=BLUE, mec=INK, mew=.5), L([], [], ls="", marker="D", ms=4.5, mfc=BLUE, mec=INK, mew=.5)], ["S1", "S3"],
         fontsize=5.8, loc="upper right", frameon=True, fancybox=False, edgecolor="0.8", handletextpad=0.2)
for x_, l in zip(ax, "abc"):
    x_.set_title(l + ".", loc="left", fontweight="bold")
    for sp in ("top", "right"): x_.spines[sp].set_visible(False)
fig.savefig("figS_rupture_area.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_rupture_area.pdf", bbox_inches="tight")
