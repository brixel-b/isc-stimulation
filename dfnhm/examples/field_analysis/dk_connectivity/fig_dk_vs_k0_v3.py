"""Check figure (v3, 16 Dec 2026: v1 colours, plus panel c = signed change vs prior coupling from fig_dk_drivers_v5 (Bernard); v1, 15 Dec 2026, Bernard): permeability change vs initial permeability, single-hole tests Jan -> Mar 2017, all 16 tested intervals.
DESCRIPTIVE, post hoc sanity check (is the change just a function of the starting permeability, i.e. regression to the mean or a test-range effect?).
a: log k1 vs log k0 with the 1:1 line; b: delta log k vs log k0. Style of fig_dk_drivers_v4. Data: data/aperture_all_intervals.csv.
Note: delta = logk1 - logk0 shares logk0's error, which biases rho(delta, logk0) negative; the expected size of that bias is printed.
usage: python3 field_analysis/dk_connectivity/fig_dk_vs_k0_v1.py <out stem>"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"; CUP, CDN = "#b2182b", "#2166ac"; MS = 30.0
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
D = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0)
nm = lambda k: k[:-2].upper() + "-" + k[-1]; BOX = dict(fc="white", ec="none", alpha=0.9, pad=0.4)
U, S = D[~D.stimulated], D[D.stimulated]
rs = lambda d: spearmanr(d.dlogk, d.logk0)
# expected spurious rho from shared error: simulate pure noise with the observed se, keep true k0 spread
rng = np.random.default_rng(0); sim = []
for _ in range(20000):
    k0t = D.logk0.values; e0 = rng.normal(0, D.se0.values); e1 = rng.normal(0, D.se1.values)
    sim.append(spearmanr((k0t + e1) - (k0t + e0), k0t + e0)[0])
sim = np.array(sim)
FW, FH = 180.0, 66.0; fig = plt.figure(figsize=(FW/25.4, FH/25.4)); axs = [fig.add_axes([x/FW, 15/FH, 44/FW, 44/FH]) for x in (12, 71, 130)]
def pts(ax, x, y, xe, ye, off):
    for k, r in D.iterrows():
        c = CUP if r.dlogk > 0 else CDN; st = bool(r.stimulated)
        ax.plot([r[x] - r[xe], r[x] + r[xe]], [r[y]]*2, c=c, lw=0.6, alpha=0.5, zorder=2)
        ax.plot([r[x]]*2, [r[y] - r[ye], r[y] + r[ye]], c=c, lw=0.6, alpha=0.5, zorder=2)
        ax.scatter(r[x], r[y], s=MS, c=c, edgecolor=INK if st else "white", lw=0.8 if st else 0.4, alpha=0.9, zorder=4)
        dx, dy, ha = off.get(k, (5, 0, "left"))
        ax.annotate(nm(k), (r[x], r[y]), xytext=(dx, dy), textcoords="offset points", fontsize=5.4, color=INK, ha=ha, va="center", zorder=5)
def style(ax, t):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.set_title(t, loc="left", fontsize=7, fontweight="bold", color=INK, pad=6)
LIM = (-18.2, -12.0)
# a
ax = axs[0]; ax.plot(LIM, LIM, c=SPC, lw=0.7, ls=(0, (3, 2)), zorder=1); ax.text(-12.2, -12.75, "1:1", fontsize=5.6, color=INK2, ha="right")
pts(ax, "logk0", "logk1", "se0", "se1", off={"prp3p1": (5, 0, "left"), "inj1p5": (-5, 0, "right"), "inj2p1": (-5, 3, "right"), "inj1p2": (5, -4, "left"),
                                            "inj2p3": (5, -3, "left"), "inj2p2": (-5, 2, "right"), "prp2p2": (-5, 0, "right"), "prp1p2": (5, -3, "left"),
                                            "inj2p5": (5, -2, "left"), "prp3p2": (-5, 3, "right"), "inj1p3": (-5, 3, "right"), "prp1p3": (5, 3, "left"),
                                            "inj1p4": (0, 8, "center"), "inj1p1": (-5, 3, "right"), "prp1p1": (5, 0, "left"), "prp2p1": (-5, 0, "right")})
ax.set_xlim(*LIM); ax.set_ylim(*LIM); ax.set_aspect("equal", adjustable="box")
ax.set_xlabel("log k₀ (m², before, Jan 2017)"); ax.set_ylabel("log k₁ (m², after, Mar 2017)"); style(ax, "a. After vs before")
# b
ax = axs[1]; ax.axhline(0, c=SPC, lw=0.6, zorder=1)
pts(ax, "logk0", "dlogk", "se0", "se_d", off={"inj1p5": (5, 0, "left"), "inj2p1": (5, 3, "left"), "inj1p2": (-5, 0, "right"), "prp2p2": (5, 0, "left"),
                                             "inj1p3": (-5, 0, "right"), "inj1p1": (0, 8, "center"), "inj1p4": (4, 7, "left"), "prp2p1": (5, 0, "left"),
                                             "prp3p2": (-5, 3, "right"), "inj2p2": (-5, 3, "right"), "prp1p3": (5, 3, "left"), "prp3p1": (5, 0, "left"),
                                             "inj2p3": (-5, -3, "right"), "prp1p1": (5, -3, "left"), "inj2p5": (5, -3, "left"), "prp1p2": (-5, 0, "right")})
ax.set_xlim(*LIM); ax.set_ylim(-1.6, 3.7); ax.set_xlabel("log k₀ (m², before)"); ax.set_ylabel("Δlog k = log(k₁ / k₀)"); style(ax, "b. Change vs initial k")
ra, rsx, ru = rs(D), rs(S), rs(U)
txt = (f"all 16: ρ = {ra[0]:+.2f} (p {ra[1]:.2f})\nstimulated 6: {rsx[0]:+.2f}\nunstimulated 10: {ru[0]:+.2f} (p {ru[1]:.2f})\n"
       f"shared-error bias: ≈ {np.median(sim):+.2f}")
ax.text(0.97, 0.97, txt, transform=ax.transAxes, ha="right", va="top", fontsize=5.6, color=INK, bbox=BOX)
# c. signed change vs pre-stimulation coupling share, unstimulated only (as fig_dk_drivers_v5 panel c; result.json, tag dkconn-results-20261215)
RJ = json.load(open(os.path.join(EX, "out", "dk_connectivity", "result.json"))); TT = pd.DataFrame(RJ["table"]).set_index("interval")
ax = axs[2]; ax.axhline(0, c=SPC, lw=0.6, zorder=1); UU = TT[~TT.stim]
OFF = {"inj2p2": (5, 2, "left"), "prp3p1": (-5, 5, "right"), "inj2p3": (0, -10, "center"), "prp1p2": (-5, 0, "right")}
for k, r in UU.iterrows():
    c = CUP if r.dlogk > 0 else CDN; se = D.loc[k, "se_d"]
    ax.plot([r.C]*2, [r.dlogk - se, r.dlogk + se], c=c, lw=0.6, alpha=0.5, zorder=2)
    ax.scatter(r.C, r.dlogk, s=MS, c=c, edgecolor="white", lw=0.4, alpha=0.9, zorder=4)
    dx, dy, ha = OFF.get(k, (5, 0, "left"))
    ax.annotate(f"{nm(k)} ({int(r.nC)})", (r.C, r.dlogk), xytext=(dx, dy), textcoords="offset points", fontsize=5.4, color=INK, ha=ha, va="center", zorder=5)
ax.set_xlim(-0.04, 0.6); ax.set_ylim(-1.6, 2.6); ax.set_xticks([0, 0.2, 0.4])
ax.set_xlabel("share of pairs with stimulated intervals\ncoupled before stimulation"); ax.set_ylabel("Δlog k"); style(ax, "c. Sign vs prior coupling")
pr_ = RJ["primary"]; rc = spearmanr(UU.dlogk, UU.C)[0]
ax.text(0.03, 0.97, f"signed: ρ = {rc:.2f} (n = 10)\nsize, pre-registered: ρ = {pr_['rho_C']:.2f}, p = {pr_['p_exact']:.2f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=5.6, color=INK, bbox=BOX)
fig.legend(handles=[L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec="white", label="increase"), L([], [], ls="", marker="o", ms=MS**0.5, mfc=CDN, mec="white", label="decrease"),
                    L([], [], ls="", marker="o", ms=MS**0.5, mfc=CUP, mec=INK, mew=0.8, label="stimulated interval"), L([], [], c=INK2, lw=0.7, label="±1 s.e."), L([], [], ls="", label="c: (n) = pairs behind each share")],
           loc="lower left", ncol=5, fontsize=5.6, frameon=False, bbox_to_anchor=(12/FW, 0.0), handletextpad=0.4, columnspacing=1.6)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT)
print("rho all", ra, "stim", rsx, "unstim", ru, "bias median", np.median(sim), "5-95%", np.percentile(sim, [5, 95]))
