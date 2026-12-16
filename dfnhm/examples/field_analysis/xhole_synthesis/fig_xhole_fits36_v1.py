"""All 36 cross-hole pairs with a Theis fit in both campaigns (v1, 16 Dec 2026; isc_style). SI figure.
Data: data/rawcri_v12/v12_curves.csv (fit table), v12_diag.pkl (binned records, Bourdet derivative, Theis fits), data/cri_paired_D_v12.csv (usable flag).
Per panel: pressure change normalised by injection rate (kPa per mL/min) vs time since injection start, before (blue) and after (red);
derivative as faint dots; Theis fit (Δp = C E1(t_c/t)) drawn as a dark line over its fitting window only.
Grey panels: not used for T, S, D, t_c (fit quality C in at least one campaign). Two records hold < 6 points in the window and have no stored curve.
usage (from dfnhm/examples): python3 field_analysis/xhole_synthesis/fig_xhole_fits36_v1.py <out stem>"""
import os, sys, pickle, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); import isc_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.special import exp1
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]; DA = os.path.join(EX, "..", "..", "data")
S.apply(); plt.rcParams.update({"xtick.labelsize": 5.5, "ytick.labelsize": 5.5})
DG = pickle.load(open(f"{DA}/rawcri_v12/v12_diag.pkl", "rb")); C = pd.read_csv(f"{DA}/rawcri_v12/v12_curves.csv")
V = pd.read_csv(f"{DA}/cri_paired_D_v12.csv")
ORD = V.source.value_counts().index.tolist(); V["o"] = V.source.map({s: i for i, s in enumerate(ORD)}); V = V.sort_values(["o", "r"]).reset_index(drop=True)
nm = lambda k: k[:-2].upper() + "-" + k[-1]
COL = {"pre": S.PRE, "post": S.POST}; FIT = {"pre": "#08306b", "post": "#67000d"}
NC, NR = 6, 6; W_, H_ = 180, 222; PW, PH = 23.5, 24.5; X0, Y0, DX, DY = 13, 22, 28.2, 33.2
fig = S.figure(W_, H_); YL = (2e-4, 0.4)
for i, r in V.iterrows():
    c_, rw = i % NC, i // NC; ax = S.axes(fig, X0 + c_ * DX, Y0 + (NR - 1 - rw) * DY, PW, PH)
    tmax = 1
    for camp in ("pre", "post"):
        row = C[(C.source == r.source) & (C.obs == r.obs) & (C.campaign == camp)].iloc[0]; key = (f"{r.source}-{r.obs}", camp)
        if key not in DG: continue
        g = DG[key]; q = row.Q; t, p = np.asarray(g["tb"]), np.asarray(g["pb"]) / q; td, d = np.asarray(g["td"]), np.asarray(g["d"]) / q
        pm = np.where(p > YL[0] * 0.5, p, np.nan); k = t > 0; ax.loglog(t[k], pm[k], c=COL[camp], lw=1.0, alpha=0.85, zorder=2); tmax = max(tmax, t.max())
        k = d > YL[0] * 0.5; ax.loglog(td[k], d[k], ls="", marker="o", ms=1.3, mec="none", mfc=COL[camp], alpha=0.45, zorder=1)
        th = g["theis"]; tw = np.geomspace(g["ts"], g["te"], 80); ax.loglog(tw, th["C_kPa"] * exp1(th["tc"] / tw) / q, c=FIT[camp], lw=0.8, ls=(0, (3, 1.2)), zorder=3)
    ax.set_xlim(10, tmax * 1.3); ax.set_ylim(*YL)
    ax.xaxis.set_major_locator(plt.LogLocator(base=10, numticks=4)); ax.yaxis.set_major_locator(plt.LogLocator(base=10, numticks=5))
    ax.xaxis.set_minor_formatter(plt.NullFormatter()); ax.yaxis.set_minor_formatter(plt.NullFormatter())
    if c_: ax.set_yticklabels([])
    for s_ in ax.spines.values(): s_.set_visible(True)
    if not r.usable: ax.set_facecolor("#f1f1f1")
    ax.text(0.04, 0.96, f"{r.q_pre} / {r.q_post}", transform=ax.transAxes, fontsize=5.4, va="top", ha="left", color=S.INK if r.usable else S.INK2, fontweight="bold" if r.usable else "normal")
    bb = ax.get_position(); fig.text(bb.x0, bb.y1 + 0.8 / H_, f"{nm(r.source)} → {nm(r.obs)}, {r.r:.1f} m", fontsize=5.6, color=S.INK, ha="left", va="bottom")
fig.text(X0 / W_, 13.5 / H_, "", fontsize=1)
fig.text((X0 + 2.5 * DX + PW / 2) / W_, 14 / H_, "time since injection start (s)", fontsize=7, ha="center", va="top", color=S.INK)
fig.text(3.5 / W_, (Y0 + 2.5 * DY + PH / 2) / H_, "Δp / Q (kPa per mL min⁻¹)", fontsize=7, rotation=90, ha="center", va="center", color=S.INK)
h = [L([], [], c=S.PRE, lw=1.0, label="before"), L([], [], c=S.POST, lw=1.0, label="after"), L([], [], ls="", marker="o", ms=2, mfc=S.INK2, mec="none", alpha=0.6, label="derivative"),
     L([], [], c=S.INK, lw=0.8, ls=(0, (3, 1.2)), label="Theis fit (fitting window)")]
fig.legend(handles=h, loc="lower left", ncol=4, fontsize=6, bbox_to_anchor=(11 / W_, 0.0), columnspacing=1.5, handlelength=2)
fig.text(178 / W_, 0.004, "A/B/C: fit quality before / after. Grey: not used (C in a campaign)\n36 pairs, 7 sources; 23 used (5 sources). Two C records: < 6 points, no curve stored",
         fontsize=5.4, color=S.INK2, ha="right", va="bottom", linespacing=1.3)
S.save(fig, OUT)
