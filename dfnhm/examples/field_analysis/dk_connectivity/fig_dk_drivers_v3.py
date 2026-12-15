"""Permeability change at the unstimulated intervals vs distance, stimulation pressure and pre-stimulation coupling (draft v3, 15 Dec 2026; v3: panel-a legend moved off PRP2-2; v2: clean log ticks in b, c title/labels/statistics no longer clipped or overlapping, a legend moved, c shows the number of pairs behind each share).
DESCRIPTIVE, post hoc except where marked. Data: out/dk_connectivity/result.json (tag dkconn-results-20261215) and data/aperture_all_intervals.csv
(standard errors). Style of fig_spacetime_v4. usage: python3 field_analysis/dk_connectivity/fig_dk_drivers_v1.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd, matplotlib, matplotlib.ticker; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import rankdata
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CUP, CDN = "#b2182b", "#2166ac"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
R = json.load(open(os.path.join(EX, "out", "dk_connectivity", "result.json"))); T = pd.DataFrame(R["table"]).set_index("interval")
SE = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0).se_d; T["se"] = SE
U = T[~T.stim]; S = T[T.stim]
nm = lambda k: k[:-2].upper() + "-" + k[-1]
sp = lambda a, b: float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])
fig, axs = plt.subplots(1, 3, figsize=(180/25.4, 66/25.4)); fig.subplots_adjust(left=0.07, right=0.965, top=0.84, bottom=0.2, wspace=0.45)
def pts(ax, D, x, y, lab=True, off=None):
    for k, r in D.iterrows():
        c = CUP if r.dlogk > 0 else CDN
        ax.errorbar(r[x], r[y], yerr=r.se, fmt="o", ms=5, mfc=c, mec="white", mew=0.5, ecolor=c, elinewidth=0.7, capsize=0, zorder=3)
        if lab: ax.annotate(nm(k), (r[x], r[y]), xytext=(off or {}).get(k, (4, 3)), textcoords="offset points", fontsize=5.6, color=INK)
def style(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
# a. |dlog k| vs distance
ax = axs[0]; ax.scatter(S.Dmin, S.absdk, s=16, facecolor="none", edgecolor="#9a9a9a", lw=0.7, zorder=2, label="stimulated (6)")
pts(ax, U, "Dmin", "absdk", off={"prp1p3": (4, -7), "inj2p2": (4, 3), "inj2p3": (4, -7), "prp1p1": (-30, -8)})
ax.set_xlabel("distance to nearest injection point (m)"); ax.set_ylabel("|Δlog k| (single-hole, Jan → Mar 2017)"); style(ax)
ax.set_title("a. Size of change vs distance", loc="left", fontsize=7, fontweight="bold")
ax.text(0.98, 0.97, f"unstimulated: ρ = {sp(U.absdk, -U.Dmin):.2f} (n = 10)\nall: ρ = {sp(T.absdk, -T.Dmin):.2f} (n = 16)", transform=ax.transAxes, ha="right", va="top", fontsize=6)
ax.legend(fontsize=5.6, frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.6), handletextpad=0.3)
# b. |dlog k| vs stimulation pressure (PRP only)
ax = axs[1]; V = U.dropna(subset=["C2"]); pts(ax, V, "C2", "absdk", off={"prp3p1": (4, 3), "prp3p2": (4, 3), "prp1p1": (4, -8), "prp1p3": (4, 3)})
ax.set_xscale("log"); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xticks([0.03, 0.1, 0.3, 1.0]); ax.set_xticklabels(["0.03", "0.1", "0.3", "1"]); ax.set_xlim(0.02, 1.2); ax.set_xlabel("max pressure response during stimulation\n(Δp_max / Δp_injection, any of the six)"); ax.set_ylabel("|Δlog k|"); style(ax)
ax.set_title("b. Size of change vs stimulation pressure", loc="left", fontsize=7, fontweight="bold")
ax.text(0.03, 0.97, f"ρ = {sp(V.absdk, V.C2):.2f} (n = 7 PRP)\ndistance, same 7: ρ = {sp(V.absdk, -V.Dmin):.2f}", transform=ax.transAxes, ha="left", va="top", fontsize=6)
# c. signed dlog k vs pre-stimulation coupling share
ax = axs[2]; pts(ax, U, "C", "dlogk", off={"prp2p1": (4, 3), "prp3p2": (4, -8), "prp1p3": (4, 3), "prp1p2": (-30, -3), "inj2p3": (-30, -6), "prp1p1": (4, -8), "prp2p2": (-34, 0), "inj2p5": (-32, -3)})
for k, r in U.iterrows(): ax.annotate(f"n={int(r.nC)}", (r.C, r.dlogk), xytext=(4, -9 if k not in ("prp1p1", "prp3p2") else 6), textcoords="offset points", fontsize=4.8, color=INK2)
ax.set_xlim(-0.04, 0.5); ax.set_ylim(-1.6, 2.2)
ax.axhline(0, c=SPC, lw=0.6); ax.set_xlabel("share of pairs with stimulated intervals\ncoupled before stimulation"); ax.set_ylabel("Δlog k (signed)"); style(ax)
ax.set_title("c. Signed change vs\nprior coupling", loc="left", fontsize=7, fontweight="bold")
p = R["primary"]
ax.text(0.02, 0.02, f"signed: ρ = {sp(U.dlogk, U.C):.2f} (n = 10)\nsize (pre-registered):\nρ = {p['rho_C']:.2f}, p = {p['p_exact']:.2f}", transform=ax.transAxes, ha="left", va="bottom", fontsize=5.8)
for a, n_ in zip(axs, ("nC", None, None)): pass
fig.text(0.07, 0.95, "Unstimulated intervals; red increase, blue decrease, bars ±1 s.e. Descriptive and post hoc, except the pre-registered size test in c (not supported).", fontsize=6, color=INK2)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
