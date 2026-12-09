"""Figures from frozen PERC6 rows (descriptive drawing only).
perc6_cpa_fig: (a) log T_app(20) vs critical-path T*, (b) vs best fair continuum predictor (flowing-only Desbarats),
(c) Spearman rho vs T-spread compression c for all predictors, (d) rho for levels vs stimulation changes.
perc6_transient_fig: (a) simulated Theis log T vs pair bottleneck, (b) rho of predictors for simulated log T and log dp(te)."""
import os, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "figures_out")
for nm in ("perc6_cpa_fig_1", "perc6_transient_fig_1"):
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
axs[2].legend(frameon=False, fontsize=5.8, loc="upper left", bbox_to_anchor=(1.02, 1.0), ncol=1, handlelength=1.8)
fig.text(0.09, 0.01, f"14 calibrated networks, 17 intervals + 100 random points each, pre and post (n = {int(np.isfinite(A1.logTapp).sum())}).\n"
         "Radial steady flow to R = 20 m; bootstrap over networks: gap to best fair continuum 0.11 [0.09, 0.12] levels, 0.17 [0.10, 0.22] changes.",
         fontsize=5.6, color=SOFT)
for e in ("png", "pdf", "svg"): fig.savefig(f"{FIG}/perc6_cpa_fig_1.{e}", dpi=300)
plt.close(fig)

# ---------------- Figure 2 (transient limit)
fig, axs = plt.subplots(1, 2, figsize=(5.2, 2.5)); plt.subplots_adjust(left=0.11, right=0.98, top=0.84, bottom=0.27, wspace=0.55)
ax = axs[0]; Cf = C[np.isfinite(C.Tb) & np.isfinite(C.simlogT)]
lo, hi = np.percentile(Cf.simlogT, [0.5, 99.5])
for st, col in (("pre", PRE), ("post", POST)):
    q = Cf[Cf.st == st]; ax.scatter(q.Tb, q.simlogT.clip(lo - 0.2, hi + 0.2), s=4, color=col, alpha=0.4, lw=0, label=st)
ax.set_ylim(lo - 0.3, hi + 0.3); ax.text(0.04, 0.95, f"ρ = {S['C']['rho_logT']:.2f}", transform=ax.transAxes, va="top", fontsize=7)
ax.set_xlabel("pair bottleneck log T$_b$"); ax.set_ylabel("simulated Theis log T (cross-hole)")
ax.set_title("a  Transient: no critical-path control", loc="left", fontsize=8.5, fontweight="bold"); ax.legend(frameon=False, fontsize=6.3, loc="lower right"); style(ax)
ax = axs[1]; ps = ["Tb", "D", "G", "H"]; nm = {"Tb": "critical path", "D": "Desbarats", "G": "geometric", "H": "harmonic"}
rT = [rho(C[p].values, C.simlogT.values) for p in ps]; rD = [rho(C[p].values, C.simlogdp.values) for p in ps]; y = np.arange(len(ps))
ax.barh(y - 0.18, rT, height=0.34, color="#444444", label="Theis log T"); ax.barh(y + 0.18, rD, height=0.34, color="#b0b0b0", label="log dp(t$_e$)")
ax.axvline(0, color=GREY, lw=0.7); ax.set_yticks(y); ax.set_yticklabels([nm[p] for p in ps]); ax.invert_yaxis(); ax.set_xlim(-0.4, 1)
ax.axvline(0.7, color=GREY, lw=0.6, ls=":"); ax.text(0.71, 3.6, "0.7", fontsize=6, color=SOFT)
ax.set_xlabel("Spearman ρ"); ax.set_title("b  All predictors weak", loc="left", fontsize=8.5, fontweight="bold"); ax.legend(frameon=False, fontsize=6.3, loc="lower right"); style(ax)
q = np.percentile(Cf.simlogT, [25, 75])
fig.text(0.11, 0.01, f"Field-design cross-hole tests simulated in the 14 networks (pairs × states, n = {len(Cf)}), Theis fits in the field windows, drained tunnel.\n"
         f"Simulated Theis log T barely varies (IQR {q[0]:.2f} to {q[1]:.2f}); storage and boundary effects dominate the transient response.", fontsize=5.6, color=SOFT)
for e in ("png", "pdf", "svg"): fig.savefig(f"{FIG}/perc6_transient_fig_1.{e}", dpi=300)
print("ok")
