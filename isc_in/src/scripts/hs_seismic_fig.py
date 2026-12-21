"""Permeability change at the six stimulated intervals vs seismic properties of each stimulation (GTS-viewer catalogue)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
D = pd.read_csv("data/hs_seismic_vs_permeability.csv", index_col=0)
COL = {"S1": "#f08a24", "S3": "#3a9e5c"}; fam = D.zone.str[:2]
P = [("logk0", "initial permeability log $k_0$ (m$^2$)", None), ("MA_max", "largest event $M_A$", None),
     ("b", "b-value (above $M_c$)", "b_se"), ("Sigma", "seismogenic index Σ", None),
     ("log_sumM0_per_V", "log Σ$M_0$ / V (relative)", None), ("r90_m", "90th-percentile distance of events (m)", None)]
fig, ax = plt.subplots(2, 3, figsize=(7.48, 5.0), layout="constrained", sharey=True); ax = ax.ravel()
for i, (k, lab, ek) in enumerate(P):
    A = ax[i]
    for f in COL:
        s = fam == f
        A.errorbar(D[k][s], D.dlogk[s], yerr=D.dlogk_se[s], xerr=D[ek][s] if ek else None, fmt="o", ms=6, c=COL[f], mec="k", mew=0.5, ecolor=COL[f], elinewidth=0.8, capsize=0, zorder=3)
    for hs, r in D.iterrows():
        A.annotate(f"{r.zone}", (r[k], r.dlogk), xytext=(4, 3), textcoords="offset points", fontsize=6, color="0.3")
    r6 = stats.pearsonr(D[k], D.dlogk)[0]; s1 = D[fam == "S1"]; r4 = stats.pearsonr(s1[k], s1.dlogk)[0]
    if k in ("logk0", "MA_max"):                                        # trends worth drawing
        xs = D[k] if k == "logk0" else s1[k]; ys = D.dlogk if k == "logk0" else s1.dlogk
        p = np.polyfit(xs, ys, 1); xx = np.linspace(xs.min(), xs.max(), 10); A.plot(xx, np.polyval(p, xx), c="0.3" if k == "logk0" else COL["S1"], lw=0.9, ls="--", zorder=2)
    A.text(0.97, 0.98, f"all 6: R² = {r6**2:.2f}\nS1 only: R² = {r4**2:.2f}", transform=A.transAxes, fontsize=6.5, va="top", ha="right"); A.set_ylim(0.5, 3.1)
    A.set_xlabel(lab); A.set_title(f"{'abcdef'[i]}.", loc="left", fontsize=8.5, fontweight="bold")
    for sp in ("top", "right"): A.spines[sp].set_visible(False)
    if i % 3 == 0: A.set_ylabel("Δlog k at injection interval")
ax[3].invert_xaxis() if False else None
h = [plt.Line2D([], [], marker="o", ls="", ms=6, mfc=COL[f], mec="k", mew=0.5) for f in COL]
fig.legend(h, ["S1 stimulations (HS1, HS2, HS3, HS8)", "S3 stimulations (HS4, HS5)"], loc="outside upper center", ncol=2, fontsize=7, frameon=False)
fig.savefig("figS_dlogk_vs_seismicity.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_dlogk_vs_seismicity.pdf", bbox_inches="tight")
