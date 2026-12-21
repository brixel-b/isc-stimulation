import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
from matplotlib.lines import Line2D as L
INK, INK2, BLUE = "#222222", "#6b6b6b", "#1f5fc9"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
V = pd.read_csv("data/villiger_compare.csv", index_col=0)
mk = lambda z: "D" if z.startswith("S3") else "o"
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.55), layout="constrained", sharey=True)
def stat(a, x, y="res_k"):
    d = V.dropna(subset=[x]); r = stats.spearmanr(d[x], d[y]); r0 = stats.spearmanr(d[x], d.dlogk)
    a.text(0.03, 0.04, f"vs residual: ρ = {r.statistic:+.2f}, p = {r.pvalue:.2f} (n = {len(d)})\nvs raw Δlog k: ρ = {r0.statistic:+.2f}, p = {r0.pvalue:.2f}",
           transform=a.transAxes, fontsize=5.7, color=INK2)
OFF = {"HS2": (-8, -11), "HS4": (5, 3), "HS5": (5, 3), "HS3": (4, 4), "HS8": (5, 3), "HS1": (5, 3)}
OFFC = {"HS2": (-22, -10), "HS4": (5, 3), "HS5": (5, 3), "HS3": (4, 4), "HS8": (5, 3), "HS1": (5, 4)}
# a. largest magnitude, top axis = rupture area of largest event
a = ax[0]
for hs, r in V.iterrows():
    a.scatter(r.MA_max, r.res_k, s=28, marker=mk(r.zone), c=BLUE, edgecolor=INK, lw=0.5, zorder=3)
    a.annotate(hs, (r.MA_max, r.res_k), xytext=OFF[hs], textcoords="offset points", fontsize=5.7, color="0.35")
a.set_xlabel(r"largest event M$_A$"); a.set_xlim(-3.75, -2.3); stat(a, "MA_max")
import warnings; warnings.filterwarnings("ignore")
t = a.secondary_xaxis("top", functions=(lambda m: np.pi*((7*10**(1.5*m + 9.045)/16e6)**(1/3))**2, lambda A: (np.log10(16e6*(A/np.pi)**1.5/7) - 9.045)/1.5))
t.set_xticks([0.05, 0.1, 0.2, 0.5]); t.set_xlabel("its rupture area (m², Δσ = 1 MPa)", fontsize=6.5); t.tick_params(labelsize=6.5)
# b. cumulative rupture area
b = ax[1]
for hs, r in V.dropna(subset=["A_cum_1"]).iterrows():
    b.plot([r.A_cum_1, r["A_cum_0.1"]], [r.res_k]*2, c=BLUE, lw=1.0, alpha=.55)
    b.scatter(np.sqrt(r.A_cum_1*r["A_cum_0.1"]), r.res_k, s=28, marker=mk(r.zone), c=BLUE, edgecolor=INK, lw=0.5, zorder=3)
    b.annotate(f"{hs} ({100*r.rupt_frac_cum_1:.1f}%)", (r["A_cum_0.1"], r.res_k), xytext=(3, -9 if hs == "HS2" else 3), textcoords="offset points", fontsize=5.7, color="0.35")
b.set_xscale("log"); b.set_xlim(0.6, 200); b.set_xlabel("cumulative rupture area (m²)\nbars: Δσ = 1–0.1 MPa; (%): of activated area"); stat(b, "A_cum_1")
# c. b-value
c = ax[2]
for hs, r in V.iterrows():
    c.errorbar(r.b, r.res_k, xerr=r.b_err, fmt="none", ecolor=BLUE, elinewidth=0.9, alpha=.55, zorder=2)
    c.scatter(r.b, r.res_k, s=28, marker=mk(r.zone), c=BLUE, edgecolor=INK, lw=0.5, zorder=3)
    c.annotate(hs, (r.b, r.res_k), xytext=OFFC[hs], textcoords="offset points", fontsize=5.7, color="0.35")
c.set_xlabel("b-value (± 1σ)"); c.set_xlim(0.8, 2.45); stat(c, "b")
c.legend([L([], [], ls="", marker="o", ms=5, mfc=BLUE, mec=INK, mew=.5), L([], [], ls="", marker="D", ms=4.5, mfc=BLUE, mec=INK, mew=.5)], ["S1", "S3"],
         fontsize=5.8, loc="upper right", frameon=True, fancybox=False, edgecolor="0.8", handletextpad=0.2)
ax[0].set_ylabel(r"Δlog k residual from k$_0$ law"); ax[0].set_ylim(-0.3, 0.25)
for x_ in ax: x_.axhline(0, c="0.75", lw=0.6, zorder=0)
for x_, l in zip(ax, "abc"):
    x_.set_title(l + ".", loc="left", fontweight="bold")
    for sp in ("right",) + (() if x_ is ax[0] else ("top",)): x_.spines[sp].set_visible(False)
fig.savefig("figS_villiger_seismic_vs_k.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_villiger_seismic_vs_k.pdf", bbox_inches="tight")
