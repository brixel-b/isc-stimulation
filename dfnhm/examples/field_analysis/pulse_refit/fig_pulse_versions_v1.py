"""Single-hole permeability/transmissivity change per interval, three versions (16 Dec 2026, DESCRIPTIVE):
original (data/aperture_all_intervals.csv), refit with equal compliance (out/pr, tag pr-results-20261216), refit with per-test
compliance from logged volume and pulse (out/pr2, tag pr2-results-20261216). b: change in compliance (pr2). Hollow pr2 marker: all
included fits of that interval in at least one campaign have R^2 < 0.95. usage: python3 .../fig_pulse_versions_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CO, CE, CC = "#9a9a9a", "#b2182b", "#2b7bba"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
I = pd.read_csv(os.path.join(EX, "out", "pr2", "intervals.csv"), index_col=0); T = pd.read_csv(os.path.join(EX, "out", "pr2", "tests.csv"))
G = T[T["T"].notna() & (T.META_MISMATCH != True)]; allpoor = G.groupby(["interval", "campaign"]).POOR.apply(lambda s: bool((s == True).all())).groupby("interval").any()
DK = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0)
STIM = ["inj1p1", "inj1p4", "inj1p3", "inj1p2", "inj1p5", "inj2p1"]; UN = DK[~DK.stimulated].sort_values("dist").index.tolist(); ORDER = STIM + UN
nm = lambda k: k[:-2].upper() + "-" + k[-1]
FW, FH = 180.0, 105.0; fig = plt.figure(figsize=(FW/25.4, FH/25.4))
ax = fig.add_axes([14/FW, 52/FH, 160/FW, 44/FH]); bx = fig.add_axes([14/FW, 16/FH, 160/FW, 22/FH], sharex=ax)
for i, k in enumerate(ORDER):
    r = I.loc[k]
    ax.plot(i - 0.22, r.dlogk_original, "o", ms=4.5, mfc=CO, mec="white", mew=0.4, zorder=3)
    if np.isfinite(r.dlogT_equalC): ax.plot(i, r.dlogT_equalC, "D", ms=4, mfc=CE, mec="white", mew=0.4, zorder=4)
    if np.isfinite(r.dlogT_C):
        poor = bool(allpoor.get(k, False)); ax.plot(i + 0.22, r.dlogT_C, "s", ms=4.2, mfc="white" if poor else CC, mec=CC, mew=1.0, zorder=5)
    if np.isfinite(r.dlogC): bx.bar(i, r.dlogC, width=0.5, color=CC, alpha=0.8)
for a in (ax, bx):
    a.axhline(0, c=SPC, lw=0.6); a.axvline(len(STIM) - 0.5, c=SPC, lw=0.6, ls=(0, (3, 2)))
    for s in ("top", "right"): a.spines[s].set_visible(False)
plt.setp(ax.get_xticklabels(), visible=False); bx.set_xticks(range(len(ORDER))); bx.set_xticklabels([nm(k) for k in ORDER], rotation=60, ha="right", fontsize=6)
ax.set_ylabel("Δlog T (post − pre)"); bx.set_ylabel("Δlog C"); ax.set_xlim(-0.6, len(ORDER) - 0.4)
ax.text(2.5, 1.01, "stimulated", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6.3, fontweight="bold", color=INK)
ax.text(len(STIM) + 4.5, 1.01, "not stimulated (by distance)", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6.3, fontweight="bold", color=INK)
fig.text(14/FW, 101.5/FH, "a. Change in local transmissivity: three versions", fontsize=7, fontweight="bold", color=INK)
fig.text(14/FW, 40.5/FH, "b. Change in system compliance (per-test volume ÷ logged pulse)", fontsize=7, fontweight="bold", color=INK)
ax.legend(handles=[L([], [], ls="", marker="o", ms=4.5, mfc=CO, mec="white", label="original"), L([], [], ls="", marker="D", ms=4, mfc=CE, mec="white", label="refit, equal compliance"),
                   L([], [], ls="", marker="s", ms=4.2, mfc=CC, mec=CC, label="refit, compliance per test"), L([], [], ls="", marker="s", ms=4.2, mfc="white", mec=CC, mew=1.0, label="… all fits poor (R² < 0.95) in a campaign")],
          loc="upper right", fontsize=5.6, frameon=False, ncol=2)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
