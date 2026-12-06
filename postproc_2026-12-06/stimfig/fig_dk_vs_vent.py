import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.8, "axes.edgecolor": "#8a8a8a"})
C = {"HS2": "#de77ae", "HS4": "#8073ac", "HS5": "#542788", "HS3": "#c51b7d", "HS8": "#8e0152", "HS1": "#f1b6da"}
A = pd.read_csv("/home/claude/isc_in/src/data/aperture_all_intervals.csv", index_col=0); H = pd.read_csv("/home/claude/isc_in/src/data/hs_injection_points.csv").set_index("hs")
B = pd.read_csv("/home/claude/audited/figures_out/shutin_backflow.csv").set_index("hs")
fig, ax = plt.subplots(figsize=(75/25.4, 62/25.4)); fig.subplots_adjust(left=0.18, right=0.96, top=0.95, bottom=0.19)
for hs in C:
    r = A.loc[H.loc[hs, "interval"]]; y = 100*B.loc[hs, "f_inj"]
    ax.errorbar(r.dlogk, y, xerr=r.se_d, fmt="o", ms=6, mfc=C[hs], mec="k" if hs == "HS8" else "white", mew=0.6, ecolor=C[hs], elinewidth=0.8, capsize=0)
    ax.annotate(f"{hs} ({H.loc[hs, 'zone']})", (r.dlogk, y), xytext=(6, 3), textcoords="offset points", fontsize=6)
x = [A.loc[H.loc[h, "interval"]].dlogk for h in C]; y = [B.loc[h, "f_inj"] for h in C]; rho, p = spearmanr(x, y)
ax.text(0.03, 0.04, f"Spearman ρ = {rho:.2f} (n = 6)", transform=ax.transAxes, ha="left", fontsize=6, color="#6b6b6b")
ax.set_xlabel("Δlog k, stimulated interval (pre → post)"); ax.set_ylabel("vented back (% of injected)"); ax.set_xlim(0.5, 2.7); ax.set_ylim(-2, 38)
for k in ("top", "right"): ax.spines[k].set_visible(False)
fig.savefig("/home/claude/audited/figures_out/dk_vs_vented.png", dpi=300); fig.savefig("/home/claude/audited/figures_out/dk_vs_vented.pdf")
print(rho, p)
