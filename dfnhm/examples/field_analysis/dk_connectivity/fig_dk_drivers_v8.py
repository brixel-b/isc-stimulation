"""Permeability change at the unstimulated intervals vs distance, stimulation pressure and pre-stimulation coupling (draft v8, 16 Dec 2026).
v8 (Bernard): changes from the compliance-aware pulse-test refit (out/pr2, tag pr2-results-20261216; compliance per test from logged
volume and pulse); statistics from the re-run of dk_conn.py on these values (out/dk_connectivity_refitC). Bars = combined half-ranges of
log T over the pre and post tests. † = all fits of that interval poor (R² < 0.95) in at least one campaign. Missing: INJ1-1 (post
unmapped), PRP2-1 (no pre), PRP2-2 and PRP3-2 (post unmapped), INJ2-4. Otherwise as v7 (Δlog k = Δlog T)."""
import os, sys, json, numpy as np, pandas as pd, matplotlib, matplotlib.ticker; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.stats import rankdata
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CUP, CDN = "#b2182b", "#2166ac"; MS = 30.0   # marker area (pt^2) = the "+1"-ish size of fig_spacetime_dk
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.minor.width": 0.5, "xtick.minor.size": 1.5, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
R = json.load(open(os.path.join(EX, "out", "dk_connectivity_refitC", "result.json"))); T = pd.DataFrame(R["table"]).set_index("interval")   # v6: equal-compliance refit
_T2 = pd.read_csv(os.path.join(EX, "out", "pr2", "tests.csv")); _G = _T2[_T2["T"].notna() & (_T2.META_MISMATCH != True)].copy(); _G["lT"] = np.log10(_G["T"])
_rg = _G.groupby(["interval", "campaign"]).lT.agg(lambda v: v.max() - v.min()).unstack(); T["se"] = np.sqrt((_rg["pre"] / 2) ** 2 + (_rg["post"] / 2) ** 2).reindex(T.index)
POOR = set(_G.groupby(["interval", "campaign"]).POOR.apply(lambda v: bool((v == True).all())).loc[lambda x: x].index.get_level_values(0))
U = T[~T.stim]; S = T[T.stim]
nm = lambda k: k[:-2].upper() + "-" + k[-1] + ("†" if k in POOR else "")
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
SL = {k_: (nm(k_), 0) for k_ in ("inj1p5", "inj1p2", "inj2p1", "inj1p3", "inj1p4")}
for k, (t, dy) in SL.items(): ax.annotate(t, (0, S.loc[k, "absdk"]), xytext=(6, dy), textcoords="offset points", fontsize=5.4, color=INK, ha="left", va="center", zorder=5)
pts(ax, U, "Dmin", "absdk", off={"prp1p1": (-5, 0, "right"), "inj2p5": (5, 0, "left"), "prp1p2": (0, 8, "center"), "prp3p1": (0, 8, "center"),
                                  "inj2p2": (5, 0, "left"), "prp1p3": (-5, 0, "right"), "inj2p3": (5, -4, "left")})
ax.set_xlim(-1.0, 17.5); ax.set_ylim(-0.3, 3.5); ax.set_xticks([0, 5, 10, 15]); ax.set_yticks([0, 1, 2, 3])
ax.set_xlabel("distance to nearest injection point (m)"); ax.set_ylabel("|Δlog k|"); style(ax, "a. Size vs distance")
ax.text(0.97, 0.97, f"unstimulated: ρ = {sp(U.absdk, -U.Dmin):.2f} (n = {len(U)})\nall {len(T)}, stimulated at 0 m: ρ = {sp(T.absdk, -T.Dmin.where(~T.stim, 0.0)):.2f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=5.6, color=INK, bbox=BOX)
# b. |dlog k| vs stimulation pressure (PRP only)
ax = axs[1]; V = U.dropna(subset=["C2"])
pts(ax, V, "C2", "absdk", off={"prp1p1": (5, 0, "left"), "prp1p2": (-5, 0, "right"), "prp1p3": (5, 0, "left"), "prp3p1": (5, 0, "left")})
ax.set_xscale("log"); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xticks([0.03, 0.1, 0.3, 1.0]); ax.set_xticklabels(["0.03", "0.1", "0.3", "1"])
ax.set_xlim(0.02, 1.2); ax.set_ylim(-0.3, 3.5); ax.set_yticks([0, 1, 2, 3])
ax.set_xlabel("peak pressure during stimulation (Δp / Δp_inj)"); ax.set_ylabel("|Δlog k|"); style(ax, "b. Size vs peak pressure")
ax.text(0.03, 0.97, f"pressure: ρ = {sp(V.absdk, V.C2):.2f} (n = {len(V)} PRP)\ndistance, same {len(V)}: ρ = {sp(V.absdk, -V.Dmin):.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=5.6, color=INK, bbox=BOX)
# c. signed dlog k vs pre-stimulation coupling share (label: interval and number of pairs behind the share)
ax = axs[2]; ax.axhline(0, c=SPC, lw=0.6, zorder=1)
pts(ax, U, "C", "dlogk", txt=lambda k, r: f"{nm(k)} ({int(r.nC)})",
    off={"prp3p1": (-5, -3, "right"), "inj2p2": (-5, 3, "right"), "inj2p3": (0, 8, "center"), "prp1p2": (5, 0, "left"), "prp1p3": (5, -2, "left"), "prp1p1": (-5, 0, "right"), "inj2p5": (5, 0, "left")})
ax.set_xlim(-0.04, 0.62); ax.set_ylim(-1.6, 3.5); ax.set_xticks([0, 0.2, 0.4])
ax.set_xlabel("share of pairs with stimulated intervals\ncoupled before stimulation"); ax.set_ylabel("Δlog k"); style(ax, "c. Sign vs prior coupling")
p = R["primary"]
ax.text(0.03, 0.97, f"signed: ρ = {sp(U.dlogk, U.C):.2f} (n = {len(U)})\nsize, pre-registered (re-run):\nρ = {p['rho_C']:.2f}, p = {p['p_exact']:.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=5.6, color=INK, bbox=BOX)
fig.legend(handles=[L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec="white", label="increase (unstimulated)"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc=CDN, mec="white", label="decrease (unstimulated)"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec=INK, mew=0.8, label="stimulated interval"),
                    L([], [], c=INK2, lw=0.7, label="range over tests"), L([], [], ls="", label="c: (n) = pairs behind share;  † poor fits")],
           loc="lower left", ncol=5, fontsize=5.6, frameon=False, bbox_to_anchor=(11/FW, 0.0), handletextpad=0.4, columnspacing=1.6)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
