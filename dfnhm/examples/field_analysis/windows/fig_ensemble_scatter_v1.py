"""Figure (25 Dec 2026, descriptive; Bernard 11:04 'ok' to option 1): where network 27 sits among all 125 passing networks.
Per network (first ensemble 13, E1 112; K9o best-placed 5 m bridges vs pre'; values from out/routes_v1.json, i.e. the server records for E1):
(a) onset-based dlog D_app vs dlog S, (b) dlog T vs dlog S (medians over pairs). Field-like = dlog D_app > 0.02 and dlog S < -0.02 (dashed
lines, pre-registered in ensemble_e1_prereg.md). Field after all six with 95 % intervals (cluster bootstrap over sources).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_ensemble_scatter_v1.py -> figures_out/paper/fig_ensemble_scatter_v1.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_ensemble_scatter_v1"); assert not os.path.exists(STEM + ".png")
T = pd.DataFrame(json.load(open(os.path.join(EX, "out", "routes_v1.json")))["networks"]); T = T[np.isfinite(T.dS) & np.isfinite(T.dDapp)]
FIELD = dict(dT=(0.18, 0.07, 0.36), dS=(-0.18, -0.27, -0.06), dDapp=(0.19, 0.12, 0.32))
n27 = T[(T.ens == "first") & (T.seed == 27)].iloc[0]; fl = T.field_like & ~((T.ens == "first") & (T.seed == 27)); ot = ~T.field_like
print("networks", len(T), "field-like", int(T.field_like.sum()))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(EX, 'field_analysis')); import isc_style as ST
CG, CB, C27 = "#b5b5b5", "#2a6fdb", "#111111"
ST.apply(); W, H = 180, 97; fig = ST.figure(W, H)
for j, (yk, ylab) in enumerate((("dDapp", "onset-based Δlog D$_{app}$ (earlier onsets →)"), ("dT", "cross-hole Δlog T (Theis)"))):
    ax = ST.axes(fig, 16 + j * 88, 22, 70, 62)
    ax.axhline(0, c=ST.SPC, lw=0.5, zorder=0); ax.axvline(0, c=ST.SPC, lw=0.5, zorder=0)
    if yk == "dDapp":
        ax.axhline(0.02, c="#777777", lw=0.6, ls=(0, (3, 2)), zorder=0); ax.axvline(-0.02, c="#777777", lw=0.6, ls=(0, (3, 2)), zorder=0)
        ax.text(-0.295, 0.335, "field-like region", fontsize=5.6, color=ST.INK2, ha="left", va="top")
    else: ax.axvline(-0.02, c="#777777", lw=0.6, ls=(0, (3, 2)), zorder=0)
    ax.scatter(T.dS[ot], T[yk][ot], s=9, c=CG, lw=0, zorder=2, label=f"other networks ({int(ot.sum())})")
    ax.scatter(T.dS[fl], T[yk][fl], s=16, c=CB, ec="white", lw=0.4, zorder=3, label=f"field-like E1 networks ({int(fl.sum())})")
    ax.scatter([n27.dS], [n27[yk]], s=30, c=C27, ec="white", lw=0.5, zorder=4, label="network 27")
    ax.annotate("27", (n27.dS, n27[yk]), xytext=(5, 4), textcoords="offset points", fontsize=6.0, fontweight="bold", color=C27)
    fx, fy = FIELD["dS"], FIELD[yk]
    ax.errorbar([fx[0]], [fy[0]], xerr=[[fx[0] - fx[1]], [fx[2] - fx[0]]], yerr=[[fy[0] - fy[1]], [fy[2] - fy[0]]], fmt="D", ms=4.2, c="#111111", mfc="white", mew=1.0, elinewidth=0.7, capsize=1.4, zorder=5, label="field (95 % interval)")
    ax.set_xlim(-0.30, 0.09); ax.set_ylim((-0.07, 0.35) if yk == "dDapp" else (-0.02, 0.38))
    ax.set_xlabel("cross-hole Δlog S (Theis; ← storage down)"); ax.set_ylabel(ylab); ST.letter(ax, "ab"[j], dx_mm=-12, dy_mm=1.5)
    if j == 0: HND = ax.get_legend_handles_labels()
fig.legend(*HND, loc="lower left", bbox_to_anchor=(16 / W, 0.8 / H), ncol=4, fontsize=5.8, frameon=False, handletextpad=0.3, columnspacing=1.4)
fig.text(16 / W, (H - 2.0) / H, f"All {len(T)} passing networks (13 first ensemble + 112 E1), best-placed 5 m bridges per stimulation, change after all six vs pre' (medians over pairs).", fontsize=5.6, color=ST.INK2, va="top")
ST.save(fig, STEM)
