"""fig_gk9c_states_v1 (29 Dec 2026): pre-registered gk9c readings (gk9c_prereg.md, tag gk9c-prereg-20261229; out/gk9c_summary_v1.json).
Network-median cross-hole change, pre' -> state, for the 9 field-like networks (scen_v28, v2 gains): Theis dlogT, dlogS, dlogD and onset
dlogD_app. Dots = networks (network 27 marked), bar = median of networks, whiskers = 10-90 % of networks (the reading interval);
field median as a horizontal line. States: G2 local opening only, K9o2 bridges only, GK9o2m bridges + re-matched local opening (primary).
Replaces fig_xhole_dT_v3 (24 Dec, three networks and pre-audit states).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_gk9c_states_v1.py"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_gk9c_states_v1"); assert not os.path.exists(STEM + ".png")
J = json.load(open(os.path.join(EX, "out", "gk9c_summary_v1.json"), encoding="utf-8")); N = pd.DataFrame(J["networks"]); F = J["field"]; RD = J["readings"]
STATES = [("G2", "local\nonly"), ("K9o2", "bridges\nonly"), ("GK9o2m", "bridges +\nlocal")]
COL = {"G2": "#e66101", "K9o2": "#0072B2", "GK9o2m": "#222222"}
PAN = [("dT", "Δlog T"), ("dS", "Δlog S"), ("dD", "Δlog D"), ("dDapp", "onset Δlog D$_{app}$")]
ST.apply(); INK, GREY = "#222222", "#9a9a9a"; fig = ST.figure(180, 58)
rng = np.random.default_rng(0)
for i, (k, lab) in enumerate(PAN):
    ax = ST.axes(fig, 17 + i * 44, 14, 29, 36)
    ax.axhline(F[k], c="#2e8b3a", lw=1.0, zorder=1); ax.axhline(0, c=GREY, lw=0.5, zorder=0)
    for j, (st, sl) in enumerate(STATES):
        v = N[N.state == st].set_index("seed")[k]; x = j + rng.uniform(-0.12, 0.12, len(v))
        ax.scatter(x, v.values, s=7, c=COL[st], alpha=0.55, lw=0, zorder=2)
        if 27 in v.index: ax.scatter([j + 0.25], [v.loc[27]], s=14, marker="D", facecolor="white", edgecolor=COL[st], lw=0.8, zorder=4)
        p10, p50, p90 = np.percentile(v.values, [10, 50, 90])
        ax.plot([j, j], [p10, p90], c=COL[st], lw=1.2, zorder=3); ax.plot([j - 0.22, j + 0.22], [p50, p50], c=COL[st], lw=2.0, zorder=3)
        if k in RD.get(st, {}):
            ax.text(j, 1.02, {"TOO SMALL": "small", "CONSISTENT": "ok", "TOO LARGE": "large"}.get(RD[st][k]["reading"], RD[st][k]["reading"]),
                    transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.0, color=COL[st])
    ax.set_xticks(range(3)); ax.set_xticklabels([s[1] for s in STATES], fontsize=5.4); ax.set_xlim(-0.5, 2.5)
    ax.set_ylabel(lab); ST.letter(ax, "abcd"[i])
    lo, hi = ax.get_ylim(); ax.set_ylim(min(lo, F[k] - 0.05), max(hi, F[k] + 0.08))
h = [L([], [], c="#2e8b3a", lw=1.0, label="field median"), L([], [], ls="", marker="o", ms=3, mfc=GREY, mec="none", label="network"),
     L([], [], ls="", marker="D", ms=3.5, mfc="white", mec=INK, label="network 27"), L([], [], c=INK, lw=1.2, label="10–90 % of networks, bar = median"), L([], [], ls="", label="top labels: pre-registered reading vs field")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=5, fontsize=5.4, handlelength=1.4, columnspacing=1.0)
ST.save(fig, STEM)
