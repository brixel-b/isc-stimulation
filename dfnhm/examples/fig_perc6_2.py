"""Figures from frozen PERC6 rows (descriptive drawing only).
perc6_cpa_fig: (a) log T_app(20) vs critical-path T*, (b) vs best fair continuum predictor (flowing-only Desbarats),
(c) Spearman rho vs T-spread compression c for all predictors, (d) rho for levels vs stimulation changes.
perc6_transient_fig: (a) simulated Theis log T vs pair bottleneck, (b) rho of predictors for simulated log T and log dp(te)."""
import os, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "figures_out")
for nm in ("perc6_cpa_fig_2",):
    for e in ("png", "pdf", "svg"): assert not os.path.exists(f"{FIG}/{nm}.{e}")
S = json.load(open(f"{FIG}/perc6_summary.json")); A = pd.read_csv(f"{FIG}/perc6_summary_rowsAB.csv"); C = pd.read_csv(f"{FIG}/perc6_summary_rowsC.csv")
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
GREY = "#8a8a8a"; SOFT = "#555555"; PRE = "#2a6fb0"; POST = "#d9771c"
def style(ax):
    for sp in ax.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    ax.tick_params(colors=SOFT, width=0.7)
def rho(x, y):
    ok = np.isfinite(x) & np.isfinite(y); return spearmanr(x[ok], y[ok])[0]
LAB = {"PC": "critical path T*", "H": "harmonic (all)", "G": "geometric (all)", "D": "Desbarats 1/r² (all)",
       "Hf": "harmonic (flowing)", "Gf": "geometric (flowing)", "Df": "Desbarats 1/r² (flowing)"}
COL = {"PC": "#111111", "H": "#b9b9b9", "G": "#8f8f8f", "D": "#5c5c5c", "Hf": "#9ec3e6", "Gf": "#5b8fd6", "Df": "#1f4e8c"}

# ---------------- Figure 1
A1 = A[A.c == 1.0]; sig = S["A"]["sigma_logT_median"]
fig = plt.figure(figsize=(7.2, 6.2)); axs = [fig.add_axes([0.09, 0.58, 0.33, 0.36]), fig.add_axes([0.52, 0.58, 0.33, 0.36]), fig.add_axes([0.09, 0.12, 0.33, 0.33]), fig.add_axes([0.66, 0.12, 0.31, 0.33])]
for ax, p, ttl in ((axs[0], "PC", "a  Critical path"), (axs[1], "Df", "b  Best fair continuum")):
    for st, col in (("pre", PRE), ("post", POST)):
        q = A1[A1.st == st]; ax.scatter(q[p], q.logTapp, s=2, color=col, alpha=0.25, lw=0, rasterized=True)
    r = rho(A1[p].values, A1.logTapp.values); ax.text(0.04, 0.95, f"ρ = {r:.2f}", transform=ax.transAxes, va="top", fontsize=7)
    ax.set_xlabel(("log T* (m²/s)" if p == "PC" else "1/r²-weighted log T, flowing")); ax.set_title(ttl, loc="left", fontsize=8.5, fontweight="bold"); style(ax)
axs[0].set_ylabel("log T$_{app}$(20 m)"); axs[1].set_ylabel("log T$_{app}$(20 m)")
lims = [min(axs[0].get_ylim()[0], axs[1].get_ylim()[0]), max(axs[0].get_ylim()[1], axs[1].get_ylim()[1])]
for ax in axs[:2]: ax.set_ylim(lims)
axs[0].scatter([], [], s=8, color=PRE, label="pre"); axs[0].scatter([], [], s=8, color=POST, label="post"); axs[0].legend(frameon=False, fontsize=6.3, loc="lower right", handletextpad=0.2)
ax = axs[2]; cs = sorted({float(k) for k in S["A"]["by_c"]})
for p in ["H", "G", "D", "Hf", "Gf", "Df", "PC"]:
    ax.plot([c * sig for c in cs], [S["A"]["by_c"][str(c)]["rho"][p] for c in cs], marker="o", ms=2.5, lw=2.0 if p == "PC" else 1.0,
            color=COL[p], ls="--" if p.endswith("f") else "-", label=LAB[p])
ax.axvline(sig, color=GREY, lw=0.7, ls=":"); ax.text(sig - 0.03, 0.03, "calibrated", fontsize=6, color=SOFT, rotation=90, va="bottom", ha="right")
ax.set_xlabel("σ of log T (compressed)"); ax.set_ylabel("Spearman ρ with log T$_{app}$"); ax.set_ylim(0, 1.02)
ax.set_title("c  Regime test", loc="left", fontsize=8.5, fontweight="bold"); style(ax)
ax = axs[3]; ch = S["B"]["changes"]["rho"]; order = ["PC", "Df", "Hf", "Gf", "D", "G", "H"]
for i, p in enumerate(order):
    ax.plot([S["A"]["by_c"]["1.0"]["rho"][p]], [i], "o", ms=4, color=COL[p], mec="black" if p == "PC" else COL[p], mew=0.5)
    ax.plot([ch[p]], [i], "D", ms=3.5, mfc="white", mec=COL[p], mew=1.0)
ax.set_yticks(range(len(order))); ax.set_yticklabels([LAB[p] for p in order], fontsize=6.3); ax.invert_yaxis(); ax.set_xlim(-0.1, 1.02)
ax.plot([], [], "o", color=SOFT, ms=4, label="levels"); ax.plot([], [], "D", mfc="white", mec=SOFT, ms=3.5, label="stimulation change")
ax.legend(frameon=False, fontsize=6.3, loc="lower right", handletextpad=0.2)
ax.set_xlabel("Spearman ρ"); ax.set_title("d  Levels vs changes", loc="left", fontsize=8.5, fontweight="bold"); style(ax)
axs[2].text(0.02, 0.02, "colours as in d; dashed = flowing fractures only", transform=axs[2].transAxes, fontsize=6, color=SOFT)
fig.text(0.09, 0.01, f"14 calibrated networks, 17 intervals + 100 random points each, pre and post (n = {int(np.isfinite(A1.logTapp).sum())}).\n"
         "Radial steady flow to R = 20 m; bootstrap over networks: gap to best fair continuum 0.11 [0.09, 0.12] levels, 0.17 [0.10, 0.22] changes.",
         fontsize=5.6, color=SOFT)
for e in ("png", "pdf", "svg"): fig.savefig(f"{FIG}/perc6_cpa_fig_2.{e}", dpi=300)
plt.close(fig)

print("ok")
