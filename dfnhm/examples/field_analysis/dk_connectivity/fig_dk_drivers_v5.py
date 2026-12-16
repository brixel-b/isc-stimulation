"""Permeability change at the unstimulated intervals vs distance, stimulation pressure and pre-stimulation coupling (draft v5, 16 Dec 2026).
v5 (Bernard): stimulated intervals plotted at distance 0 in a (they are the injection intervals; v4 used the 0.2-2.5 m offset of the
interval midpoint from the HS injection point), with ±1 s.e. and labels; the all-16 rho in a is computed with those zeros (as plotted).
v4 (Bernard: closer to fig_spacetime_dk_v6): same marker vocabulary as panel a of that figure (red increase / blue decrease, white edge,
stimulated intervals black-edged), ink labels at 5.4 pt, statistics in white boxes, shared figure legend at the bottom instead of the grey
header line, one-line panel titles, pair counts folded into the labels of c, label overlaps in a removed (PRP1-1 / PRP1-3 were ambiguous in v3).
Earlier: v3 panel-a legend moved off PRP2-2; v2 clean log ticks in b, c labels no longer clipped.
DESCRIPTIVE, post hoc except where marked. Data: out/dk_connectivity/result.json (tag dkconn-results-20261215) and
data/aperture_all_intervals.csv (standard errors). usage: python3 field_analysis/dk_connectivity/fig_dk_drivers_v4.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd, matplotlib, matplotlib.ticker; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.stats import rankdata
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CUP, CDN = "#b2182b", "#2166ac"; MS = 30.0   # marker area (pt^2) = the "+1"-ish size of fig_spacetime_dk
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.minor.width": 0.5, "xtick.minor.size": 1.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
R = json.load(open(os.path.join(EX, "out", "dk_connectivity", "result.json"))); T = pd.DataFrame(R["table"]).set_index("interval")
T["se"] = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0).se_d
U = T[~T.stim]; S = T[T.stim]
nm = lambda k: k[:-2].upper() + "-" + k[-1]
sp = lambda a, b: float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])
BOX = dict(fc="white", ec="none", alpha=0.9, pad=0.4)
fig = plt.figure(figsize=(180/25.4, 67/25.4)); FW, FH = 180.0, 67.0
W, H, Y0 = 44/FW, 44/FH, 16/FH; axs = [fig.add_axes([x/FW, Y0, W, H]) for x in (12, 71, 130)]
def pts(ax, D, x, y, off, txt=None):
    for k, r in D.iterrows():
        c = CUP if r.dlogk > 0 else CDN
        ax.plot([r[x]]*2, [r[y] - r.se, r[y] + r.se], c=c, lw=0.7, alpha=0.6, zorder=2, solid_capstyle="butt")
        ax.scatter(r[x], r[y], s=MS, c=c, edgecolor="white", lw=0.4, alpha=0.9, zorder=4)
        dx, dy, ha = off.get(k, (5, 0, "left")); ax.annotate(txt(k, r) if txt else nm(k), (r[x], r[y]), xytext=(dx, dy), textcoords="offset points",
                                                           fontsize=5.4, color=INK, ha=ha, va="center", zorder=5)
def style(ax, title):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.set_title(title, loc="left", fontsize=7, fontweight="bold", color=INK, pad=6)
# a. |dlog k| vs distance (all 16; stimulated black-edged as in fig_spacetime_dk)
ax = axs[0]
for k, r in S.iterrows():   # v5: at distance 0
    ax.plot([0, 0], [r.absdk - r.se, r.absdk + r.se], c=CUP, lw=0.7, alpha=0.6, zorder=2, solid_capstyle="butt")
    ax.scatter(0, r.absdk, s=MS, c=CUP, edgecolor=INK, lw=0.8, alpha=0.9, zorder=3)
SL = {"inj1p5": ("INJ1-5", 0), "inj1p2": ("INJ1-2", 3), "inj2p1": ("INJ2-1", -4), "inj1p3": ("INJ1-3", 0), "inj1p1": ("INJ1-1, INJ1-4", 0)}
for k, (t, dy) in SL.items(): ax.annotate(t, (0, S.loc[k, "absdk"]), xytext=(6, dy), textcoords="offset points", fontsize=5.4, color=INK, ha="left", va="center", zorder=5)
pts(ax, U, "Dmin", "absdk", off={"inj2p5": (-4, 7, "right"), "inj2p2": (-3, 7, "right"), "prp1p3": (-5, 0, "right"), "prp1p1": (0, -9, "center"),
                                  "inj2p3": (5, -3, "left"), "prp3p1": (0, 8, "center")})
ax.set_xlim(-1.0, 17.5); ax.set_ylim(-0.15, 3.0); ax.set_xticks([0, 5, 10, 15]); ax.set_yticks([0, 1, 2])
ax.set_xlabel("distance to nearest injection point (m)"); ax.set_ylabel("|Δlog k|"); style(ax, "a. Size vs distance")
ax.text(0.97, 0.97, f"unstimulated: ρ = {sp(U.absdk, -U.Dmin):.2f} (n = 10)\nall 16, stimulated at 0 m: ρ = {sp(T.absdk, -T.Dmin.where(~T.stim, 0.0)):.2f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=5.6, color=INK, bbox=BOX)
# b. |dlog k| vs stimulation pressure (PRP only)
ax = axs[1]; V = U.dropna(subset=["C2"])
pts(ax, V, "C2", "absdk", off={"prp2p2": (-5, 0, "right"), "prp1p2": (-5, 0, "right"), "prp1p1": (0, 8, "center"), "prp3p2": (0, 17, "center")})
ax.set_xscale("log"); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xticks([0.03, 0.1, 0.3, 1.0]); ax.set_xticklabels(["0.03", "0.1", "0.3", "1"])
ax.set_xlim(0.02, 1.2); ax.set_ylim(-0.15, 2.5); ax.set_yticks([0, 1, 2])
ax.set_xlabel("peak pressure during stimulation (Δp / Δp_inj)"); ax.set_ylabel("|Δlog k|"); style(ax, "b. Size vs peak pressure")
ax.text(0.03, 0.97, f"pressure: ρ = {sp(V.absdk, V.C2):.2f} (n = 7 PRP)\ndistance, same 7: ρ = {sp(V.absdk, -V.Dmin):.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=5.6, color=INK, bbox=BOX)
# c. signed dlog k vs pre-stimulation coupling share (label: interval and number of pairs behind the share)
ax = axs[2]; ax.axhline(0, c=SPC, lw=0.6, zorder=1)
pts(ax, U, "C", "dlogk", txt=lambda k, r: f"{nm(k)} ({int(r.nC)})",
    off={"inj2p2": (5, 2, "left"), "prp3p1": (-5, 5, "right"), "inj2p3": (0, -10, "center"), "prp1p2": (-5, 0, "right")})
ax.set_xlim(-0.04, 0.6); ax.set_ylim(-1.6, 2.6); ax.set_xticks([0, 0.2, 0.4])
ax.set_xlabel("share of pairs with stimulated intervals\ncoupled before stimulation"); ax.set_ylabel("Δlog k"); style(ax, "c. Sign vs prior coupling")
p = R["primary"]
ax.text(0.03, 0.97, f"signed: ρ = {sp(U.dlogk, U.C):.2f} (n = 10)\nsize, pre-registered: ρ = {p['rho_C']:.2f}, p = {p['p_exact']:.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=5.6, color=INK, bbox=BOX)
fig.legend(handles=[L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec="white", label="increase (unstimulated)"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc=CDN, mec="white", label="decrease (unstimulated)"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec=INK, mew=0.8, label="stimulated interval"),
                    L([], [], c=INK2, lw=0.7, label="±1 s.e."), L([], [], ls="", label="c: (n) = pairs behind each share")],
           loc="lower left", ncol=5, fontsize=5.6, frameon=False, bbox_to_anchor=(11/FW, 0.0), handletextpad=0.4, columnspacing=1.6)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
