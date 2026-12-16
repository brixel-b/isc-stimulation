"""Change in local transmissivity vs distance to the nearest injection point (16 Dec 2026, DESCRIPTIVE), two versions of the pulse-test
refit: a) equal compliance pre/post (out/pr, tag pr-results-20261216); b) compliance per test from logged volume and pulse (out/pr2, tag
pr2-results-20261216). Stimulated intervals at 0 m (as fig_dk_drivers_v5). Distances: out/dk_connectivity/result.json (Dmin).
Hollow in b: all included fits of that interval poor (R^2 < 0.95) in at least one campaign. Style of fig_dk_drivers_v5.
usage: python3 field_analysis/pulse_refit/fig_dT_distance_v1.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CUP, CDN = "#b2182b", "#2166ac"; MS = 30.0
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
TB = pd.DataFrame(json.load(open(os.path.join(EX, "out", "dk_connectivity", "result.json")))["table"]).set_index("interval")
I1 = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0); I2 = pd.read_csv(os.path.join(EX, "out", "pr2", "intervals.csv"), index_col=0)
T2 = pd.read_csv(os.path.join(EX, "out", "pr2", "tests.csv")); G = T2[T2["T"].notna() & (T2.META_MISMATCH != True)]
poor2 = G.groupby(["interval", "campaign"]).POOR.apply(lambda s: bool((s == True).all())).groupby("interval").any()
D = TB[["stim", "Dmin"]].copy(); D["x"] = np.where(D.stim, 0.0, D.Dmin); D["a"] = I1.dlogT_refit.reindex(D.index); D["b"] = I2.dlogT_C.reindex(D.index)
nm = lambda k: k[:-2].upper() + "-" + k[-1]
FW, FH = 180.0, 80.0; fig = plt.figure(figsize=(FW/25.4, FH/25.4)); axs = [fig.add_axes([x/FW, 18/FH, 70/FW, 52/FH]) for x in (16, 104)]
OFF = {"a": {"prp2p2": (5, -5), "inj2p5": (5, -3), "prp1p1": (-5, -4), "inj2p2": (5, -4), "inj2p3": (5, 3), "prp3p1": (-2, -8), "prp3p2": (5, 4), "prp1p2": (5, 4), "prp1p3": (-5, 5)},
       "b": {"inj2p5": (5, -3), "prp1p1": (-5, -4), "inj2p2": (5, -4), "inj2p3": (5, 3), "prp3p1": (-5, -4), "prp1p2": (5, 4), "prp1p3": (-5, -5)}}
for ax, col, title in ((axs[0], "a", "a. Equal compliance pre/post"), (axs[1], "b", "b. Compliance per test")):
    ax.axhline(0, c=SPC, lw=0.6, zorder=1); Q = D.dropna(subset=[col])
    for k, r in Q.iterrows():
        v = r[col]; c = CUP if v > 0 else CDN; hol = col == "b" and bool(poor2.get(k, False))
        ax.scatter(r.x, v, s=MS, zorder=4, **(dict(facecolor="white", edgecolor=c, lw=1.0) if hol else dict(c=c, edgecolor=INK if r.stim else "white", lw=0.8 if r.stim else 0.4)))
        if not r.stim and k in OFF[col]:
            dx, dy = OFF[col][k]; ax.annotate(nm(k), (r.x, v), xytext=(dx, dy), textcoords="offset points", fontsize=5.4, color=INK, ha="left" if dx > 0 else "right", va="center")
    U = Q[~Q.stim]; ru = spearmanr(U[col].abs(), -U.x); ra = spearmanr(Q[col].abs(), -Q.x)
    ax.text(0.97, 0.97, f"|Δ| vs closeness, not stimulated: ρ = {ru.statistic:.2f} (n = {len(U)})\nall, stimulated at 0 m: ρ = {ra.statistic:.2f} (n = {len(Q)})",
            transform=ax.transAxes, ha="right", va="top", fontsize=5.8, color=INK, bbox=dict(fc="white", ec="none", alpha=0.9, pad=0.4))
    ax.set_xlim(-1.0, 17.5); ax.set_ylim(-1.6, 3.8); ax.set_xticks([0, 5, 10, 15])
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.set_xlabel("distance to nearest injection point (m)"); ax.set_ylabel("Δlog T (post − pre), pulse tests")
    ax.set_title(title, loc="left", fontsize=7, fontweight="bold", color=INK, pad=6)
fig.legend(handles=[L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec="white", label="increase"), L([], [], ls="", marker="o", ms=MS**0.5, mfc=CDN, mec="white", label="decrease"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec=INK, mew=0.8, label="stimulated interval (at 0 m)"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc="white", mec=CDN, mew=1.0, label="b: all fits poor in a campaign")],
           loc="lower center", ncol=4, fontsize=5.8, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
