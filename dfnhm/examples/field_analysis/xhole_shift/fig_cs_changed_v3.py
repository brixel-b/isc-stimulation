"""CS shape-changed pairs (v3: labels moved off the curves, y range, 22 Dec 2026; isc_style; descriptive, from frozen out/cs/pairs_main.csv). Columns: a SAME reference pair from
the same source (INJ2-4 -> PRP1-2) and the three pairs classed SHAPE CHANGED (misfit > 0.10 log10): INJ2-4 -> INJ2-2, INJ2-1, INJ1-5.
Top row: dp/Q (lines) and derivative (dots), before (blue) and after (red). Bottom row: before and the after curve shifted back by the best
CS shift (time / 10^dlogD, dp/Q * 10^dlogT); where the flow geometry is unchanged the two lie on each other.
usage (repository root): python3 dfnhm/examples/field_analysis/xhole_shift/fig_cs_changed_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..")); import cs, xr, isc_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
OUT = sys.argv[1]; S.apply()
P = pd.read_csv(f"{xr.ROOT}/out/cs/pairs_main.csv").set_index(["source", "obs"])
PAIRS = [("inj2p4", "prp1p2"), ("inj2p4", "inj2p2"), ("inj2p4", "inj2p1"), ("inj2p4", "inj1p5")]
nm = lambda k: k[:-2].upper() + "-" + k[-1]; m_ = lambda s: s.replace("-", "−")
W_, H_ = 180, 112; PW, PH = 36, 36; X0, DX = 15, 41.5; YT, YB = 66, 16; YL = (2e-4, 0.4)
fig = S.figure(W_, H_)
for j, (src, obs) in enumerate(PAIRS):
    r = P.loc[(src, obs)]; row = xr.V[(xr.V.source == src) & (xr.V.obs == obs)].iloc[0]; C = {}
    for camp in ("pre", "post"):
        t, x = xr.load(camp, src, row.pre_test if camp == "pre" else row.post_test, obs); C[camp] = cs.prep_xy(t, x, r.Qpre if camp == "pre" else r.Qpost)
    A = S.axes(fig, X0 + j * DX, YT, PW, PH); B = S.axes(fig, X0 + j * DX, YB, PW, PH); tmax = max(C["pre"]["t"].max(), C["post"]["t"].max())
    for camp, col, lw in (("pre", S.PRE, 1.1), ("post", S.POST, 1.1)):
        c = C[camp]; p = np.where(c["up"], c["p"], np.nan); d = np.where(c["ud"], c["d"], np.nan)
        A.loglog(c["t"], p, c=col, lw=lw); A.loglog(c["t"], d, ls="", marker="o", ms=1.6, mec="none", mfc=col, alpha=0.55)
        if camp == "pre": B.loglog(c["t"], p, c=col, lw=lw); B.loglog(c["t"], d, ls="", marker="o", ms=1.6, mec="none", mfc=col, alpha=0.55)
    c = C["post"]; ts = c["t"] * 10 ** r.dlogD; f = 10 ** r.dlogT
    B.loglog(ts, np.where(c["up"], c["p"] * f, np.nan), c=S.POST, lw=1.1, ls=(0, (3, 1.2)))
    B.loglog(ts, np.where(c["ud"], c["d"] * f, np.nan), ls="", marker="o", ms=2.0, mec=S.POST, mfc="none", mew=0.5, alpha=0.85)
    for ax in (A, B):
        ax.set_xlim(10, tmax * 1.5 * max(1, 10 ** max(r.dlogD, 0))); ax.set_ylim(*YL)
        ax.xaxis.set_major_locator(plt.LogLocator(base=10, numticks=5)); ax.yaxis.set_major_locator(plt.LogLocator(base=10, numticks=5))
        ax.xaxis.set_minor_formatter(plt.NullFormatter()); ax.yaxis.set_minor_formatter(plt.NullFormatter())
        if j: ax.set_yticklabels([])
    A.set_xticklabels([])
    cls = {"SAME": "same shape (reference)", "CHANGED": "shape changed"}[r["shape"]]
    A.set_title(f"{nm(src)} → {nm(obs)}, {r.r:.1f} m", fontsize=6.5, color=S.INK, pad=3)
    A.text(0.95, 0.05, cls, transform=A.transAxes, fontsize=6, va="bottom", ha="right", color=S.INK, fontweight="bold")
    ul = j in (1, 3); B.text(0.05 if ul else 0.95, 0.95 if ul else 0.05, m_(f"shift: T {r.dlogT:+.2f}, D {r.dlogD:+.2f}\nmisfit {r.misfit:.3f} log₁₀"), transform=B.transAxes, fontsize=6, va="top" if ul else "bottom", ha="left" if ul else "right", multialignment="left" if ul else "right",
           color=S.INK, linespacing=1.3)
    S.letter(A, "abcd"[j], dx_mm=-2 if j else -11); S.letter(B, "efgh"[j], dx_mm=-2 if j else -11)
fig.text((X0 + 1.5 * DX + PW / 2) / W_, 8.5 / H_, "time since injection start (s)", fontsize=7, ha="center", va="top", color=S.INK)
for y0, s in ((YT, "as measured"), (YB, "after shifted back")):
    fig.text(3.5 / W_, (y0 + PH / 2) / H_, f"Δp / Q (kPa per mL min⁻¹)\n{s}", fontsize=6.5, rotation=90, ha="center", va="center", color=S.INK, linespacing=1.3)
h = [L([], [], c=S.PRE, lw=1.1, label="before"), L([], [], c=S.POST, lw=1.1, label="after"), L([], [], c=S.POST, lw=1.1, ls=(0, (3, 1.2)), label="after, shifted back"),
     L([], [], ls="", marker="o", ms=2.5, mfc=S.INK2, mec="none", alpha=0.6, label="derivative")]
fig.legend(handles=h, loc="lower left", ncol=4, fontsize=6, bbox_to_anchor=(13 / W_, 0.0), columnspacing=1.4, handlelength=2)
fig.text(178 / W_, 0.004, "CS rule: misfit ≤ 0.05 same, 0.05–0.10 similar, > 0.10 changed", fontsize=5.6, color=S.INK2, ha="right", va="bottom")
S.save(fig, OUT)
