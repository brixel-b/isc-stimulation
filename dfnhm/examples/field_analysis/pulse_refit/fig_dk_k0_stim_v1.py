"""Delta log k vs log k0 for the six stimulated (injection) intervals: original values (data/aperture_all_intervals.csv) and refit
change (out/pr, tag pr-results-20261216; free alpha, and alpha = 1e-5). log k0 = original pre fits in both. DESCRIPTIVE.
Style of fig_dk_vs_k0_v4 (Bernard's reference aesthetic). usage: python3 field_analysis/pulse_refit/fig_dk_k0_stim_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, TK, BX = "#222222", "#555555", "#666666"; BLUE, GREY = "#2b7bba", "#a8a8a8"
plt.rcParams.update({"font.size": 7.5, "font.family": "DejaVu Sans", "axes.linewidth": 0.8, "axes.edgecolor": BX, "axes.labelcolor": INK, "xtick.color": TK, "ytick.color": TK,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 3, "ytick.major.size": 3, "mathtext.default": "it"})
D = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0); PR = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0)
PATCH = {"inj1p1": "S1.2", "inj1p2": "S1.1", "inj1p3": "S3.2", "inj1p4": "S3.1", "inj1p5": "S1.0", "inj2p1": "S1.3"}
S = D[D.stimulated].copy(); S["refit"] = PR.dlogT_refit.reindex(S.index); S["a5"] = PR["dlogT_refit_a1e-5"].reindex(S.index)
fig, ax = plt.subplots(figsize=(95/25.4, 80/25.4)); fig.subplots_adjust(left=0.15, right=0.97, top=0.93, bottom=0.27)
ax.axhline(0, c=GREY, lw=0.7, zorder=1)
off = {"inj1p5": (6, 4), "inj1p2": (6, 6), "inj2p1": (-6, -6), "inj1p3": (6, 5), "inj1p1": (-6, 6), "inj1p4": (6, -6)}
for k, r in S.iterrows():
    mk, ms = ("o", 6) if PATCH[k].startswith("S1") else ("D", 5.4)
    ax.plot([r.logk0] * 2, [r.dlogk, r.refit], c=GREY, lw=0.8, zorder=2)
    ax.plot(r.logk0, r.dlogk, ls="", marker=mk, ms=ms, mfc="white", mec=GREY, mew=1.0, zorder=3)
    ax.plot(r.logk0, r.a5, ls="", marker="_", ms=7, mec=BLUE, mew=1.2, zorder=4)
    ax.plot(r.logk0, r.refit, ls="", marker=mk, ms=ms, mfc=BLUE, mec="black", mew=0.6, zorder=5)
    dx, dy = off[k]; ax.annotate(PATCH[k], (r.logk0, r.refit), xytext=(dx, dy), textcoords="offset points", fontsize=6.5, color=INK, ha="left" if dx > 0 else "right", va="center")
ro, rr, ra = (spearmanr(S.logk0, S[c]) for c in ("dlogk", "refit", "a5"))
ax.text(0.97, 0.97, f"original: ρ = {ro.statistic:.2f} (p {ro.pvalue:.3f})\nrefit: ρ = {rr.statistic:.2f} (p {rr.pvalue:.3f})\nrefit, α = 10⁻⁵: ρ = {ra.statistic:.2f} (p {ra.pvalue:.2f})",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=TK)
for s in ax.spines.values(): s.set_visible(True)
ax.set_xlim(-17.6, -13.5); ax.set_xticks([-17, -16, -15, -14]); ax.set_ylim(-0.3, 2.8); ax.set_xlabel("pre-stimulation log $k_0$ (m²)"); ax.set_ylabel("log($k_1/k_0$)")
fig.legend(handles=[L([], [], ls="", marker="o", ms=6, mfc=BLUE, mec="black", mew=0.6, label="refit, S1 patch"), L([], [], ls="", marker="D", ms=5.4, mfc=BLUE, mec="black", mew=0.6, label="refit, S3 patch"),
                    L([], [], ls="", marker="o", ms=6, mfc="white", mec=GREY, mew=1.0, label="original value"), L([], [], ls="", marker="_", ms=7, mec=BLUE, mew=1.2, label="refit with α = 10⁻⁵")],
           loc="lower center", ncol=2, fontsize=6.5, frameon=False, bbox_to_anchor=(0.55, 0.0))
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
print(S[["logk0", "dlogk", "refit", "a5"]].round(2))
