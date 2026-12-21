"""XR check figure (v1, 21 Dec 2026; isc_style): all 36 paired cross-hole records, raw records binned 10 per decade and divided by the
rate, Bourdet derivative (dots), XR common window (shaded) and Theis fits (dashed, over the window). Grey panels: excluded (window too
short) or not usable (quality C). Text: XR quality before / after, or the exclusion.
usage (from the repository root): python3 dfnhm/examples/field_analysis/xhole_refit/fig_xr_fits36_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..")); import xr, isc_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from matplotlib.patches import Patch
from scipy.special import exp1
OUT = sys.argv[1]; S.apply(); plt.rcParams.update({"xtick.labelsize": 5.5, "ytick.labelsize": 5.5})
P = pd.read_csv(f"{xr.ROOT}/out/xr/pairs_main.csv"); ORD = P.source.value_counts().index.tolist()
P["o"] = P.source.map({s: i for i, s in enumerate(ORD)}); P = P.sort_values(["o", "r"]).reset_index(drop=True)
nm = lambda k: k[:-2].upper() + "-" + k[-1]; COL = {"pre": S.PRE, "post": S.POST}; FIT = {"pre": "#08306b", "post": "#67000d"}
NC, NR = 6, 6; W_, H_ = 180, 222; PW, PH = 23.5, 24.5; X0, Y0, DX, DY = 13, 22, 28.2, 33.2; YL = (2e-4, 0.4)
fig = S.figure(W_, H_)
for i, r in P.iterrows():
    c_, rw = i % NC, i // NC; ax = S.axes(fig, X0 + c_ * DX, Y0 + (NR - 1 - rw) * DY, PW, PH); tmax = 1
    row = xr.V[(xr.V.source == r.source) & (xr.V.obs == r.obs)].iloc[0]
    if r.admissible: ax.axvspan(r.wts_pre, r.wte_pre, color="#e9e9e9", lw=0, zorder=0)
    for camp in ("pre", "post"):
        tb, pb, db, sig, q = xr.prep(row, camp); Q = r.Qpre if camp == "pre" else r.Qpost; tmax = max(tmax, tb.max())
        pm = np.where(pb / Q > YL[0] * 0.5, pb / Q, np.nan); ax.loglog(tb, pm, c=COL[camp], lw=1.0, alpha=0.85, zorder=2)
        dm = np.where(db / Q > YL[0] * 0.5, db / Q, np.nan); ax.loglog(tb, dm, ls="", marker="o", ms=1.3, mec="none", mfc=COL[camp], alpha=0.45, zorder=1)
        if isinstance(r.get(f"q_{camp}"), str) and r[f"q_{camp}"]:
            tw = np.geomspace(r[f"wts_{camp}"], r[f"wte_{camp}"], 60); ax.loglog(tw, r[f"C_kPa_{camp}"] * exp1(r[f"tc_{camp}"] / tw) / Q, c=FIT[camp], lw=0.8, ls=(0, (3, 1.2)), zorder=3)
    ax.set_xlim(10, tmax * 1.3); ax.set_ylim(*YL)
    ax.xaxis.set_major_locator(plt.LogLocator(base=10, numticks=4)); ax.yaxis.set_major_locator(plt.LogLocator(base=10, numticks=5))
    ax.xaxis.set_minor_formatter(plt.NullFormatter()); ax.yaxis.set_minor_formatter(plt.NullFormatter())
    if c_: ax.set_yticklabels([])
    for s_ in ax.spines.values(): s_.set_visible(True)
    if not r.usable: ax.set_facecolor("#f6f6f6")
    lab = f"{r.q_pre} / {r.q_post}" if r.admissible else "window too short"
    ax.text(0.04, 0.96, lab, transform=ax.transAxes, fontsize=5.2, va="top", ha="left", color=S.INK if r.usable else S.INK2, fontweight="bold" if r.usable else "normal")
    bb = ax.get_position(); fig.text(bb.x0, bb.y1 + 0.8 / H_, f"{nm(r.source)} → {nm(r.obs)}, {r.r:.1f} m", fontsize=5.6, color=S.INK, ha="left", va="bottom")
fig.text((X0 + 2.5 * DX + PW / 2) / W_, 14 / H_, "time since injection start (s)", fontsize=7, ha="center", va="top", color=S.INK)
fig.text(3.5 / W_, (Y0 + 2.5 * DY + PH / 2) / H_, "Δp / Q (kPa per mL min⁻¹)", fontsize=7, rotation=90, ha="center", va="center", color=S.INK)
h = [L([], [], c=S.PRE, lw=1.0, label="before"), L([], [], c=S.POST, lw=1.0, label="after"), L([], [], ls="", marker="o", ms=2, mfc=S.INK2, mec="none", alpha=0.6, label="derivative"),
     L([], [], c=S.INK, lw=0.8, ls=(0, (3, 1.2)), label="Theis fit"), Patch(facecolor="#e9e9e9", label="common window")]
fig.legend(handles=h, loc="lower left", ncol=5, fontsize=6, bbox_to_anchor=(11 / W_, 0.0), columnspacing=1.4, handlelength=2)
fig.text(178 / W_, 0.004, "XR refit, derivative-based common windows (tag xr-prereg-20261221)\nA/B/C: fit quality before / after; grey: excluded or not usable",
         fontsize=5.4, color=S.INK2, ha="right", va="bottom", linespacing=1.3)
S.save(fig, OUT)
