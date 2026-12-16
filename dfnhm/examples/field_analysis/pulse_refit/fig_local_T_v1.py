"""Local (single-hole, pulse-test) transmissivity before and after stimulation, per interval (v1, 16 Dec 2026). FIELD DATA, descriptive.
a: log T pre (original fits), post as in data/aperture_all_intervals.csv (original), and post from the refit (pre original + refit
   delta log T, equal compliance; out/pr, tag pr-results-20261216). T = k rho g h / mu with h = interval length from
   data/ISC_interval_coordinates.csv (a per-interval constant: it does not affect pre-post differences). Bars: original +-1 s.e.;
   refit = range of log tau over the post tests. Intervals whose post values come from the row-shifted part of posths_pt_summary.txt
   are marked with a dagger.
b: change in log T, original vs refit (free alpha; open = alpha fixed at 1e-5).
usage: python3 field_analysis/pulse_refit/fig_local_T_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]; DA = os.path.join(EX, "..", "..", "data")
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CPRE, CORI, CREF = "#4d4d4d", "#b0b0b0", "#b2182b"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
DK = pd.read_csv(f"{DA}/aperture_all_intervals.csv", index_col=0); PR = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0)
IC = pd.read_csv(f"{DA}/ISC_interval_coordinates.csv"); IC["key"] = IC.interval.str.replace(".", "", regex=False).str.lower(); IC = IC.set_index("key")
SHIFT = {"inj2p5", "prp1p1", "prp1p2", "prp1p3", "prp2p1", "prp2p2", "prp3p1", "prp3p2"}
STIM = ["inj1p1", "inj1p4", "inj1p3", "inj1p2", "inj1p5", "inj2p1"]; HS = dict(zip(STIM, ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]))
UN = DK[~DK.stimulated].sort_values("dist").index.tolist(); ORDER = STIM + UN
nm = lambda k: k[:-2].upper() + "-" + k[-1]
c = np.log10(1000 * 9.81 / 0.00089)
def lT(k, logk): return logk + c + np.log10(IC.loc[k, "bottom_m"] - IC.loc[k, "top_m"])
FW, FH = 180.0, 90.0; fig = plt.figure(figsize=(FW/25.4, FH/25.4))
ax = fig.add_axes([14/FW, 26/FH, 104/FW, 50/FH]); bx = fig.add_axes([136/FW, 26/FH, 40/FW, 50/FH])
for i, k in enumerate(ORDER):
    p0, p1 = lT(k, DK.loc[k, "logk0"]), lT(k, DK.loc[k, "logk1"])
    ax.errorbar(i - 0.18, p0, yerr=DK.loc[k, "se0"], fmt="o", ms=4, mfc="white", mec=CPRE, ecolor=CPRE, elinewidth=0.7, mew=0.9, zorder=4)
    ax.errorbar(i, p1, yerr=DK.loc[k, "se1"], fmt="s", ms=3.5, mfc=CORI, mec=CORI, ecolor=CORI, elinewidth=0.7, zorder=3)
    if k in PR.index and np.isfinite(PR.loc[k, "dlogT_refit"]):
        pr = p0 + PR.loc[k, "dlogT_refit"]; h = PR.loc[k, "post_logtau_rng"] / 2
        ax.errorbar(i + 0.18, pr, yerr=h, fmt="D", ms=3.6, mfc=CREF, mec="white", ecolor=CREF, elinewidth=0.7, mew=0.4, zorder=5)
        ax.plot([i - 0.18, i + 0.18], [p0, pr], c=CREF, lw=0.6, alpha=0.5, zorder=2)
    else: ax.text(i + 0.18, p0, "–", ha="center", va="center", color=CREF, fontsize=7)
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels([nm(k) + ("†" if k in SHIFT else "") for k in ORDER], rotation=60, ha="right", fontsize=6)
for j, k in enumerate(STIM): ax.text(j, 1.02, HS[k], transform=ax.get_xaxis_transform(), ha="center", fontsize=5.6, color=INK2)
ax.axvline(len(STIM) - 0.5, c=SPC, lw=0.6, ls=(0, (3, 2)))
ax.text((len(STIM) - 1) / 2, 1.09, "stimulated", transform=ax.get_xaxis_transform(), ha="center", fontsize=6.3, color=INK, fontweight="bold")
ax.text(len(STIM) + (len(UN) - 1) / 2, 1.09, "not stimulated (by distance to nearest injection)", transform=ax.get_xaxis_transform(), ha="center", fontsize=6.3, color=INK, fontweight="bold")
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.set_ylabel("log T (m²/s), pulse tests"); ax.set_xlim(-0.6, len(ORDER) - 0.4)
fig.text(14/FW, 86/FH, "a. Local transmissivity, before and after", fontsize=7, fontweight="bold", color=INK)
ax.legend(handles=[L([], [], ls="", marker="o", ms=4, mfc="white", mec=CPRE, label="before (original fits)"), L([], [], ls="", marker="s", ms=3.5, mfc=CORI, mec=CORI, label="after, original"),
                   L([], [], ls="", marker="D", ms=3.6, mfc=CREF, mec="white", label="after, refit (equal compliance)"), L([], [], ls="", label="† post value from the row-shifted summary")],
          loc="lower left", fontsize=5.6, frameon=False, ncol=4, bbox_to_anchor=(0.0, -0.5), handletextpad=0.3)
# b
J = PR.dropna(subset=["dlogT_refit", "dlogk_original"])
bx.plot((-1.5, 3), (-1.5, 3), c=SPC, lw=0.8, ls=(0, (3, 2)), zorder=1); bx.axhline(0, c=SPC, lw=0.5); bx.axvline(0, c=SPC, lw=0.5)
off = {"prp1p2": (5, 0), "inj2p5": (-5, -5), "prp2p2": (-5, -5), "inj2p2": (5, -4), "inj2p3": (-5, 4), "prp1p1": (5, -9), "inj1p2": (5, -3)}
for k, r in J.iterrows():
    col = CUP = "#b2182b" if r.dlogT_refit > 0 else "#2166ac"; st = bool(r.stimulated)
    bx.scatter(r.dlogk_original, r.dlogT_refit, s=18, c=col, edgecolor=INK if st else "white", lw=0.8 if st else 0.4, zorder=4)
    bx.scatter(r.dlogk_original, r["dlogT_refit_a1e-5"], s=12, facecolor="none", edgecolor=col, lw=0.6, zorder=3)
    if k in off:
        dx, dy = off[k]; bx.annotate(nm(k), (r.dlogk_original, r.dlogT_refit), xytext=(dx, dy), textcoords="offset points", fontsize=5.4, color=INK, ha="left" if dx > 0 else "right", va="center")
bx.set_xlim(-1.5, 3); bx.set_ylim(-1.5, 3); bx.set_aspect("equal", adjustable="box")
for s in ("top", "right"): bx.spines[s].set_visible(False)
bx.set_xlabel("Δlog T, original"); bx.set_ylabel("Δlog T, refit"); fig.text(128/FW, 86/FH, "b. Original vs refit change", fontsize=7, fontweight="bold", color=INK)
bx.text(0.98, 0.02, "open: α fixed 10⁻⁵\nblack edge: stimulated", transform=bx.transAxes, ha="right", va="bottom", fontsize=5.4, color=INK2)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
