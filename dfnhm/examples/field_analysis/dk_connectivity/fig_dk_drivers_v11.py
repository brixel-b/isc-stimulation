"""Permeability (transmissivity) change at the unstimulated intervals vs distance, stimulation pressure and pre-stimulation coupling (draft v11, 25 Dec 2026). v11: panel-c statistics on four narrower lines (the box hid PRP2-2 in v10). v10: panel-c title shortened (reached the figure edge in v9), statistics boxes drawn above the error bars. v9 (Bernard, 25 Dec): from v7 (adopted equal-compliance refit, out/pr; v8 used the per-test-compliance
sensitivity refit PR2 and is superseded); wording "cross-hole response" instead of coupling; p$_{inj}$ label; PNG only. v7 (Bernard): axes as Δlog k; k = T μ/(ρ g h) with the same h pre and post, so Δlog k = Δlog T (values unchanged).
v6 (Bernard: go with equal compliance): changes are the equal-compliance pulse-test refit (out/pr, tag pr-results-20261216); statistics from
the re-run on refit data (out/dk_connectivity_refit, same code as the pre-registered dk_conn.py). Bars = combined half-ranges of log tau over
the pre and post tests (not standard errors). PRP2-1 (no usable pre record) and INJ2-4 (no pre test) absent. Otherwise as v5."""
import os, sys, json, numpy as np, pandas as pd, matplotlib, matplotlib.ticker; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.stats import rankdata
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
assert not os.path.exists(OUT + ".png"), OUT + ".png"
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CUP, CDN = "#b2182b", "#2166ac"; MS = 30.0   # marker area (pt^2) = the "+1"-ish size of fig_spacetime_dk
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.minor.width": 0.5, "xtick.minor.size": 1.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
R = json.load(open(os.path.join(EX, "out", "dk_connectivity_refit", "result.json"))); T = pd.DataFrame(R["table"]).set_index("interval")   # v6: equal-compliance refit
_P = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0); T["se"] = (np.sqrt((_P.pre_logtau_rng / 2) ** 2 + (_P.post_logtau_rng / 2) ** 2)).reindex(T.index)   # half-ranges over tests, combined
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
SL = {"inj1p5": ("INJ1-5", 0), "inj2p1": ("INJ2-1", 0), "inj1p2": ("INJ1-2", 0), "inj1p1": ("INJ1-1", 0), "inj1p3": ("INJ1-3, INJ1-4", 0)}
for k, (t, dy) in SL.items(): ax.annotate(t, (0, S.loc[k, "absdk"]), xytext=(6, dy), textcoords="offset points", fontsize=5.4, color=INK, ha="left", va="center", zorder=5)
pts(ax, U, "Dmin", "absdk", off={"prp2p2": (5, -6, "left"), "prp1p3": (-5, 3, "right"), "prp1p2": (2, -8, "center"), "prp1p1": (-5, 3, "right"), "inj2p5": (5, 2, "left"),
                                  "inj2p2": (4, 7, "left"), "inj2p3": (0, -8, "center"), "prp3p2": (5, 0, "left"), "prp3p1": (-4, -7, "right")})
ax.set_xlim(-1.0, 17.5); ax.set_ylim(-0.3, 3.5); ax.set_xticks([0, 5, 10, 15]); ax.set_yticks([0, 1, 2, 3])
ax.set_xlabel("distance to nearest injection point (m)"); ax.set_ylabel("|Δlog k|"); style(ax, "a. Size vs distance")
ax.text(0.97, 0.97, f"unstimulated: ρ = {sp(U.absdk, -U.Dmin):.2f} (n = {len(U)})\nall {len(T)}, stimulated at 0 m: ρ = {sp(T.absdk, -T.Dmin.where(~T.stim, 0.0)):.2f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=5.6, color=INK, bbox=BOX, zorder=10)
# b. |dlog k| vs stimulation pressure (PRP only)
ax = axs[1]; V = U.dropna(subset=["C2"])
pts(ax, V, "C2", "absdk", off={"prp2p2": (-5, 0, "right"), "prp1p2": (-5, 0, "right"), "prp1p1": (0, 8, "center"), "prp3p2": (0, 8, "center"), "prp3p1": (5, 0, "left"), "prp1p3": (5, 0, "left")})
ax.set_xscale("log"); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xticks([0.03, 0.1, 0.3, 1.0]); ax.set_xticklabels(["0.03", "0.1", "0.3", "1"])
ax.set_xlim(0.02, 1.2); ax.set_ylim(-0.3, 3.5); ax.set_yticks([0, 1, 2, 3])
ax.set_xlabel("peak pressure during stimulation (Δp / Δp$_{inj}$)"); ax.set_ylabel("|Δlog k|"); style(ax, "b. Size vs peak pressure")
ax.text(0.03, 0.97, f"pressure: ρ = {sp(V.absdk, V.C2):.2f} (n = {len(V)} PRP)\ndistance, same {len(V)}: ρ = {sp(V.absdk, -V.Dmin):.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=5.6, color=INK, bbox=BOX, zorder=10)
# c. signed dlog k vs pre-stimulation coupling share (label: interval and number of pairs behind the share)
ax = axs[2]; ax.axhline(0, c=SPC, lw=0.6, zorder=1)
pts(ax, U, "C", "dlogk", txt=lambda k, r: f"{nm(k)} ({int(r.nC)})",
    off={"prp3p2": (5, 0, "left"), "prp3p1": (-5, -6, "right"), "inj2p2": (0, -8, "center"), "inj2p3": (0, 8, "center"), "prp1p2": (5, -5, "left"), "prp1p3": (5, 5, "left"), "prp1p1": (0, -9, "center"), "inj2p5": (5, 0, "left"), "prp2p2": (5, 0, "left")})
ax.set_xlim(-0.04, 0.62); ax.set_ylim(-1.6, 3.5); ax.set_xticks([0, 0.2, 0.4])
ax.set_xlabel("share of pairs with stimulated intervals\nresponding before stimulation"); ax.set_ylabel("Δlog k"); style(ax, "c. Sign vs prior response")
p = R["primary"]
ax.text(0.03, 0.97, f"signed: ρ = {sp(U.dlogk, U.C):.2f} (n = {len(U)})\nsize, pre-registered\n(re-run): ρ = {p['rho_C']:.2f},\np = {p['p_exact']:.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=5.6, color=INK, bbox=BOX, zorder=10)
fig.legend(handles=[L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec="white", label="increase (unstimulated)"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc=CDN, mec="white", label="decrease (unstimulated)"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec=INK, mew=0.8, label="stimulated interval"),
                    L([], [], c=INK2, lw=0.7, label="range over tests"), L([], [], ls="", label="c: (n) = pairs behind each share")],
           loc="lower left", ncol=5, fontsize=5.6, frameon=False, bbox_to_anchor=(11/FW, 0.0), handletextpad=0.4, columnspacing=1.6)
fig.savefig(OUT + ".png", dpi=300); print("saved", OUT)
