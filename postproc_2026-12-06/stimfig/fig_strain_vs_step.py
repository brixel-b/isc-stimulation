import pandas as pd, numpy as np, matplotlib, matplotlib.ticker; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr, pearsonr
plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.8, "font.family": "DejaVu Sans"})
HSC = {"HS4": "#8073ac", "HS5": "#542788", "HS1": "#f1b6da", "HS2": "#de77ae", "HS3": "#c51b7d", "HS8": "#8e0152"}
d = pd.read_csv("/home/claude/audited/figures_out/indicators_vs_path.csv").set_index("hs")
DMIN = {"HS2": 4.9, "HS4": 3.6, "HS5": 4.1, "HS3": 4.6, "HS8": 3.0, "HS1": 12.1}
fig, ax = plt.subplots(figsize=(85/25.4, 70/25.4))
off = {"HS2": (4, -10), "HS3": (-4, 10), "HS1": (7, 9), "HS4": (-8, 6), "HS5": (6, -3), "HS8": (0, -11)}
for h, r in d.iterrows():
    ax.scatter(r.fbg_peak_max, r.stepD, s=55, c=HSC[h], lw=0, zorder=3)
    ax.annotate(f"{h} ({DMIN[h]:.1f} m)", (r.fbg_peak_max, r.stepD), xytext=off[h], textcoords="offset points",
                ha="right" if off[h][0] < 0 else ("center" if off[h][0] == 0 else "left"), va="center", fontsize=6.5)
ax.axhline(0, c="#8a8a8a", lw=0.6, zorder=1)
rs, ps = spearmanr(d.fbg_peak_max, d.stepD); rp, pp = pearsonr(np.log10(d.fbg_peak_max), d.stepD)
ax.text(0.03, 0.80, f"Spearman ρ = {rs:+.2f} (exact perm. p = 0.008)\nPearson r (log strain) = {rp:+.2f} (p = {pp:.2f})\nn = 6; distance = nearest FBG sensor",
        transform=ax.transAxes, va="top", ha="left", fontsize=6.3)
ax.set_xscale("log"); ax.set_xlim(20, 1000); ax.set_xticks([20, 50, 100, 200, 500, 1000]); ax.set_xticklabels(["20", "50", "100", "200", "500", "1000"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(-0.04, 0.34)
ax.set_xlabel("peak FBG strain (µε, log scale)"); ax.set_ylabel("Δlog D step, v9 median")
for s in ax.spines.values(): s.set_color("#8a8a8a")
fig.tight_layout(); fig.savefig("/home/claude/audited/figures_out/strain_vs_stepD.png", dpi=300); fig.savefig("/home/claude/audited/figures_out/strain_vs_stepD.pdf")
