"""CS check figure (v1, 21 Dec 2026; isc_style): for each of the 36 pairs, before (blue) and after (red, thin) curves of dp/Q with
derivative (dots), and the after curve shifted back by the CS estimate (red dashed: time / 10^dlogD, dp/Q * 10^dlogT), which should lie on
the before curve where the shape is unchanged. Text: dlog T, dlog D and shape class, or NOT DETERMINABLE / AMBIGUOUS.
usage (repository root): python3 dfnhm/examples/field_analysis/xhole_shift/fig_cs_overlay36_v1.py <out stem>"""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..")); import cs, xr, isc_style as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
OUT = sys.argv[1]; S.apply(); plt.rcParams.update({"xtick.labelsize": 5.5, "ytick.labelsize": 5.5})
P = pd.read_csv(f"{xr.ROOT}/out/cs/pairs_main.csv"); ORD = P.source.value_counts().index.tolist()
P["o"] = P.source.map({s: i for i, s in enumerate(ORD)}); P = P.sort_values(["o", "r"]).reset_index(drop=True)
nm = lambda k: k[:-2].upper() + "-" + k[-1]; m_ = lambda s: s.replace("-", "−")
NC, NR = 6, 6; W_, H_ = 180, 222; PW, PH = 23.5, 24.5; X0, Y0, DX, DY = 13, 22, 28.2, 33.2; YL = (2e-4, 0.4)
fig = S.figure(W_, H_)
for i, r in P.iterrows():
    c_, rw = i % NC, i // NC; ax = S.axes(fig, X0 + c_ * DX, Y0 + (NR - 1 - rw) * DY, PW, PH); tmax = 1
    row = xr.V[(xr.V.source == r.source) & (xr.V.obs == r.obs)].iloc[0]; C = {}
    for camp in ("pre", "post"):
        t, x = xr.load(camp, r.source, row.pre_test if camp == "pre" else row.post_test, r.obs); C[camp] = cs.prep_xy(t, x, r.Qpre if camp == "pre" else r.Qpost)
    for camp, col, lw in (("pre", S.PRE, 1.0), ("post", S.POST, 0.6)):
        c = C[camp]; tmax = max(tmax, c["t"].max()); p = np.where(c["up"], c["p"], np.nan); d = np.where(c["ud"], c["d"], np.nan)
        ax.loglog(c["t"], p, c=col, lw=lw, alpha=0.9); ax.loglog(c["t"], d, ls="", marker="o", ms=1.2, mec="none", mfc=col, alpha=0.45)
    ok = bool(r.determinable) and not bool(r.get("ambiguous", False))
    if ok:
        c = C["post"]; ts = c["t"] * 10 ** r.dlogD; f = 10 ** r.dlogT
        ax.loglog(ts, np.where(c["up"], c["p"] * f, np.nan), c=S.POST, lw=1.0, ls=(0, (3, 1.2)))
        ax.loglog(ts, np.where(c["ud"], c["d"] * f, np.nan), ls="", marker="o", ms=1.6, mec=S.POST, mfc="none", mew=0.4, alpha=0.8)
        lab = m_(f"T {r.dlogT:+.2f}  D {r.dlogD:+.2f}\n{r['shape'].lower()}")
    else: lab = "ambiguous" if bool(r.determinable) else "not determinable"
    ax.set_xlim(10, tmax * 1.3 * max(1, 10 ** (r.dlogD if ok and r.dlogD > 0 else 0))); ax.set_ylim(*YL)
    ax.xaxis.set_major_locator(plt.LogLocator(base=10, numticks=4)); ax.yaxis.set_major_locator(plt.LogLocator(base=10, numticks=5))
    ax.xaxis.set_minor_formatter(plt.NullFormatter()); ax.yaxis.set_minor_formatter(plt.NullFormatter())
    if c_: ax.set_yticklabels([])
    for s_ in ax.spines.values(): s_.set_visible(True)
    if not (ok and r.usable): ax.set_facecolor("#f6f6f6")
    ax.text(0.04, 0.96, lab, transform=ax.transAxes, fontsize=5.0, va="top", ha="left", linespacing=1.15,
            color=S.INK if ok and r.usable else S.INK2, fontweight="bold" if ok and r.usable else "normal")
    bb = ax.get_position(); fig.text(bb.x0, bb.y1 + 0.8 / H_, f"{nm(r.source)} → {nm(r.obs)}, {r.r:.1f} m", fontsize=5.6, color=S.INK, ha="left", va="bottom")
fig.text((X0 + 2.5 * DX + PW / 2) / W_, 14 / H_, "time since injection start (s)", fontsize=7, ha="center", va="top", color=S.INK)
fig.text(3.5 / W_, (Y0 + 2.5 * DY + PH / 2) / H_, "Δp / Q (kPa per mL min⁻¹)", fontsize=7, rotation=90, ha="center", va="center", color=S.INK)
h = [L([], [], c=S.PRE, lw=1.0, label="before"), L([], [], c=S.POST, lw=0.6, label="after"), L([], [], c=S.POST, lw=1.0, ls=(0, (3, 1.2)), label="after, shifted back"),
     L([], [], ls="", marker="o", ms=2, mfc=S.INK2, mec="none", alpha=0.6, label="derivative")]
fig.legend(handles=h, loc="lower left", ncol=4, fontsize=6, bbox_to_anchor=(11 / W_, 0.0), columnspacing=1.4, handlelength=2)
fig.text(178 / W_, 0.004, m_("CS curve shift (tag cs-prereg-20261221, amendments 1–2); T, D: change in log10\ngrey: not determinable, ambiguous or shape changed"),
         fontsize=5.4, color=S.INK2, ha="right", va="bottom", linespacing=1.3)
S.save(fig, OUT)
