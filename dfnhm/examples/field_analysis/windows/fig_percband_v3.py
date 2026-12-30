"""fig_percband_v3 (30 Dec 2026; v2: statistics text in c still over points; v1: curves in b hidden behind each other, text in c over a point; display of percband (pre-registered) and dz_distance_check_v1 (descriptive); no new numbers).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_percband_v1.py -> figures_out/paper/fig_percband_v1.png"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path.insert(0, os.path.join(EX, "field_analysis")); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_percband_v3"); assert not os.path.exists(STEM + ".png")
O = os.path.join(EX, "out", "percband"); P = json.load(open(os.path.join(O, "p_band.json"), encoding="utf-8"))
DZ = json.load(open(os.path.join(EX, "out", "dz_distance_check_v1.json"), encoding="utf-8"))
D = pd.read_csv(os.path.join(O, "d_deadend.csv"), encoding="utf-8"); DS = json.load(open(os.path.join(O, "d_summary.json"), encoding="utf-8"))
# Changed: panel c statistics moved to the empty upper left (v2 had them over points).
# Shows: Damage zones and dead ends in the 9 model networks: (a) distance of damage-zone fractures from their fault core, model medians and
#   90th percentiles against the log-derived exponential profile (S1 median 0.41 m, S3 0.61 m); (b) probability that S1 or S3 damage
#   fractures alone span the ISC box, against density relative to actual (zero at every density up to 3x); (c) change in dead-end volume
#   share against change in model apparent storativity per pair (within-network rho +0.17, p 0.019).
# Methods:
# 1. Networks: 9 field-like v16u8 networks; damage fractures from the generator, distance = fracture centre to nearest core trace.
# 2. Profile: excess intensity proportional to exp(-d/beta), beta 0.64 m (S1) and 1.02 m (S3), from the borehole logs (v15_prereg.md).
# 3. Spanning: box = well nodes +- 5 m; S1/S3 damage fractures pooled from 3 networks and thinned to each density; 90 draws per density.
# 4. Dead ends: Yoon et al. (2023) blocks off the source-observer path; share of volume (length x aperture) within 10 m of either interval.
# 5. Storativity: model logS from the stored boundary-free window fits, before (pre) and after (GK9o2m); statistic: mean within-network rho.
ST.apply(); W, H = 180.0, 66.0; fig = ST.figure(W, H)
ax = ST.axes(fig, 14, 14, 44, 44); d = np.linspace(0, 4, 200)
for F in ("S1", "S3"):
    b = DZ[F]["beta"]; col = ST.FAULT[F]
    ax.plot(d, 1 - np.exp(-d / b), c=col, lw=1.1)
    for k, (key, mk) in enumerate((("gen", "o"), ("kept", "s"))):
        v = DZ[F][key]; ax.plot(v["median"], 0.5, mk, ms=3.4, mfc=col if key == "gen" else "white", mec=col, mew=0.8)
        ax.plot(v["p90"], 0.9, mk, ms=3.4, mfc=col if key == "gen" else "white", mec=col, mew=0.8)
ax.axhline(0.5, c=ST.INK2, lw=0.3); ax.axhline(0.9, c=ST.INK2, lw=0.3)
ax.set_xlim(0, 4); ax.set_ylim(0, 1.02); ax.set_xlabel("distance from fault core (m)"); ax.set_ylabel("cumulative share of damage fractures")
ax.set_title("damage fractures hug the cores", loc="left", fontsize=7, pad=3); ST.letter(ax, "a")
ax = ST.axes(fig, 74, 14, 40, 44)
for F in ("S1", "S3"):
    for dname, ls in (("inter_well", "-"), ("perpendicular", (0, (3, 2)))):
        v = P[F][dname]; fv = sorted(float(k) for k in v["P"]); pv = [v["P"][str(k) if str(k) in v["P"] else (str(int(k)) if float(k).is_integer() else str(k))] for k in fv]
        ax.plot(fv, pv, ls=ls, marker="o", ms=2.6, c=ST.FAULT[F], lw=0.9, mfc=ST.FAULT[F], mec="white", mew=0.3)
ax.axvline(1, c=ST.INK2, lw=0.6); ax.text(1.05, 0.93, "actual\ndensity", fontsize=5.3, color=ST.INK2, va="top")
ax.set_xlim(0, 3.2); ax.set_ylim(-0.04, 1.02); ax.set_xlabel("density relative to actual"); ax.set_ylabel("spanning probability")
ax.set_title("damage fractures alone\n(all 4 curves at 0)", loc="left", fontsize=7, pad=3); ST.letter(ax, "b")
ax = ST.axes(fig, 130, 14, 46, 44)
Wd = D.pivot_table(index=["seed", "pair"], columns="state", values=["DE", "logS"]).dropna().reset_index()
Wd.columns = ["seed", "pair", "DE_post", "DE_pre", "logS_post", "logS_pre"]
dDE, dS = 100 * (Wd.DE_post - Wd.DE_pre), Wd.logS_post - Wd.logS_pre
ax.plot(dDE, dS, "o", ms=2.6, mfc=ST.INK2, mec="white", mew=0.3, alpha=0.8, ls="")
ax.axhline(0, c=ST.INK2, lw=0.3); ax.axvline(0, c=ST.INK2, lw=0.3)
s = DS["D3_change"]; ax.text(0.04, 0.80, f"within-network ρ = {s['stat']:.2f}, p = {s['p']:.3f}\n{s['n_pairs']} pairs, 9 networks", transform=ax.transAxes, fontsize=5.6, va="top", color=ST.INK)
ax.set_xlabel("Δ dead-end share (% points)"); ax.set_ylabel("Δ log₁₀ S (model, after − before)")
ax.set_title("stimulation: dead ends vs storage", loc="left", fontsize=7, pad=3); ST.letter(ax, "c")
h = [Line2D([], [], c=ST.FAULT["S1"], lw=1.1, label="S1"), Line2D([], [], c=ST.FAULT["S3"], lw=1.1, label="S3"),
     Line2D([], [], c=ST.INK2, lw=1.1, label="exp(−d/β) profile (a); inter-well (b)"), Line2D([], [], c=ST.INK2, lw=0.9, ls=(0, (3, 2)), label="perpendicular (b)"),
     Line2D([], [], ls="", marker="o", ms=3.2, mfc=ST.INK2, mec=ST.INK2, label="generated: median, p90"), Line2D([], [], ls="", marker="s", ms=3.2, mfc="white", mec=ST.INK2, label="kept in flow network")]
fig.legend(handles=h, loc="lower left", ncol=6, fontsize=5.4, bbox_to_anchor=(10 / W, 0.5 / H), frameon=False, columnspacing=0.9, handletextpad=0.3)
ST.save(fig, STEM); plt.close(fig); print("saved", STEM)
