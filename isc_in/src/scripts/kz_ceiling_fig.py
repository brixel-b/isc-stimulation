"""Residual-permeability ceiling: ISC stimulated intervals on the global k-z picture.
a. k-z with Manning & Ingebritsen (1999) mean curve, Ingebritsen & Manning (2010) transient curve and Achtziger-Zupancic et al. (2017)
   crystalline-rock trend; b. log k1 vs log k0 with 1:1 line and the extrapolated zero-gain point."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
Z = 0.48                                                     # ISC depth below surface (km)
K = pd.read_csv("data/pre_post_interval_k.csv", index_col=0); H = pd.read_csv("data/hs_injection.csv").set_index("interval")
ST = ["inj1p5", "inj1p2", "inj2p1", "inj1p1", "inj1p3", "inj1p4"]; S = K.loc[ST].copy(); S["zone"] = H.loc[ST, "shear_zone"].values
O = K.drop(ST).dropna(subset=["logk0", "logk1"])
COL = {"S1": "#f08a24", "S3": "#3a9e5c"}
MI = lambda z: -14 - 3.2*np.log10(z); IM = lambda z: -11.5 - 3.2*np.log10(z); AZ = lambda z: -16.3 - 1.5*np.log10(z)
r = stats.linregress(S.logk0, S.dlogk); kstar = -r.intercept/r.slope
rng = np.random.default_rng(1); bs = []
for _ in range(4000):
    s = S.sample(len(S), replace=True, random_state=rng.integers(1e9))
    if s.logk0.nunique() > 2: q = stats.linregress(s.logk0, s.dlogk); bs.append(-q.intercept/q.slope)
lo, hi = np.percentile(bs, [2.5, 97.5])
fig, ax = plt.subplots(1, 2, figsize=(7.48, 3.9), layout="constrained", gridspec_kw={"width_ratios": [1, 1.05]})
# a. k-z
A = ax[0]; z = np.logspace(-2, np.log10(30), 200)
A.fill_betweenx(z, MI(z), IM(z), color="#e9e4f3", lw=0, zorder=0)
A.plot(MI(z), z, c="k", lw=1.2, label="mean crust, log k = −14 − 3.2 log z\n(Manning & Ingebritsen 1999)")
A.plot(IM(z), z, c="k", lw=1.0, ls="--", label="transient, log k = −11.5 − 3.2 log z\n(Ingebritsen & Manning 2010)")
A.plot(AZ(z[z <= 2]), z[z <= 2], c="#6a51a3", lw=1.2, ls="-.", label="crystalline rock, log k = −16.3 − 1.5 log z\n(Achtziger-Zupančič et al. 2017; data to 2 km)")
A.axvspan(lo, hi, color="#1f5fc9", alpha=0.13, lw=0, zorder=0); A.axvline(kstar, c="#1f5fc9", lw=1.0, zorder=1)
A.text(kstar + 0.15, 9, f"ISC zero-gain\npoint {kstar:.1f}", color="#1f5fc9", fontsize=6.5, va="center")
jit = np.linspace(0.86, 1.16, len(S))
for (i, row), j in zip(S.iterrows(), jit):
    c = COL[row.zone[:2]]; zz = Z*j
    A.annotate("", xy=(row.logk1, zz), xytext=(row.logk0, zz), arrowprops=dict(arrowstyle="-|>", color=c, lw=0.9, mutation_scale=7), zorder=3)
    A.scatter(row.logk0, zz, s=16, facecolor="w", edgecolor=c, lw=1.0, zorder=4); A.scatter(row.logk1, zz, s=18, c=c, edgecolor="k", lw=0.4, zorder=5)
A.set_yscale("log"); A.set_ylim(20, 0.05); A.set_xlim(-20, -9); A.set_xlabel("log permeability k (m$^2$)"); A.set_ylabel("depth z (km)")
A.axhline(Z, c="0.7", lw=0.5, ls=":", zorder=0); A.text(-19.8, Z*0.78, "ISC, 0.48 km", fontsize=6.5, color="0.4")
A.legend(fontsize=5.8, loc="upper center", bbox_to_anchor=(0.5, -0.16), frameon=False, handlelength=2.6, labelspacing=0.5, ncol=1)
A.set_title("a. stimulated ISC faults on the crustal k–z picture", loc="left", fontsize=8.5, fontweight="bold")
for sp in ("top", "right"): A.spines[sp].set_visible(False)
# b. k1 vs k0
B = ax[1]; x = np.linspace(-18.3, -11.5, 50)
B.fill_between(x, x, -11.5, color="0.96", lw=0, zorder=0); B.plot(x, x, c="0.5", lw=0.8, zorder=1); B.text(-12.15, -11.85, "1:1", fontsize=6.5, color="0.4", rotation=45)
for v, ls, lab in [(MI(Z), "-", "mean crust at 0.48 km"), (AZ(Z), "-.", "crystalline trend at 0.48 km")]:
    B.axhline(v, c="k" if ls == "-" else "#6a51a3", lw=0.9, ls=ls, zorder=1); B.text(-18.2, v + 0.08, f"{lab} ({v:.1f})", fontsize=6.2, color="k" if ls == "-" else "#6a51a3", va="bottom")
B.text(-18.2, -11.75, f"transient curve at 0.48 km: {IM(Z):.1f} (off scale)", fontsize=6.2, color="0.3", va="top")
B.scatter(O.logk0, O.logk1, s=10, c="#c8c8c8", lw=0, zorder=2, label="other intervals (not injected)")
xx = np.linspace(S.logk0.min() - 0.3, kstar, 30); B.plot(xx, xx + r.slope*xx + r.intercept, c="#1f5fc9", lw=1.1, zorder=3)
B.axvspan(lo, hi, color="#1f5fc9", alpha=0.13, lw=0, zorder=0)
B.scatter([kstar], [kstar], marker="D", s=30, c="#1f5fc9", ec="k", lw=0.5, zorder=6)
for i, row in S.iterrows():
    c = COL[row.zone[:2]]
    B.errorbar(row.logk0, row.logk1, xerr=row.se0, yerr=row.se1, fmt="o", ms=5.5, c=c, mec="k", mew=0.5, ecolor=c, elinewidth=0.8, zorder=5)
    B.annotate(row.zone, (row.logk0, row.logk1), xytext=(4, 4) if row.zone == "S1.1" else (4, -9), textcoords="offset points", fontsize=6, color="0.3")
B.text(0.97, 0.03, f"log k$_1$ = {1 + r.slope:.2f} log k$_0$ {r.intercept:+.2f}  (R² = {r.rvalue**2:.2f}, n = 6)\nzero-gain point log k* = {kstar:.1f} (95%: {lo:.1f} to {hi:.1f})\nrange: k$_0$ {np.ptp(S.logk0):.1f} → k$_1$ {np.ptp(S.logk1):.1f} orders",
       transform=B.transAxes, ha="right", va="bottom", fontsize=6.3)
B.set_xlim(-18.3, -11.5); B.set_ylim(-18.3, -11.5); B.set_aspect("equal")
B.set_xlabel("log k$_0$ before stimulation (m$^2$)"); B.set_ylabel("log k$_1$ after stimulation (m$^2$)")
B.set_title("b. convergence of residual permeability", loc="left", fontsize=8.5, fontweight="bold")
for sp in ("top", "right"): B.spines[sp].set_visible(False)
h = [plt.Line2D([], [], marker="o", ls="", ms=5.5, mfc=COL[f], mec="k", mew=0.5) for f in COL] + [plt.Line2D([], [], marker="o", ls="", ms=4, mfc="#c8c8c8", mec="none")]
B.legend(h, ["S1 injection intervals", "S3 injection intervals", "other intervals"], fontsize=6.2, loc="lower right", bbox_to_anchor=(1.0, 0.17), frameon=False)
fig.savefig("figS_kz_ceiling.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_kz_ceiling.pdf", bbox_inches="tight")
print(round(kstar, 2), round(lo, 2), round(hi, 2), round(MI(Z), 2), round(IM(Z), 2), round(AZ(Z), 2))
