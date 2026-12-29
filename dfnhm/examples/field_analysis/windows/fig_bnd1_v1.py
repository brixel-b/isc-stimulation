"""fig_bnd1_v1 (29 Dec 2026, DESCRIPTIVE figure of bnd1, drawn after its summary): (a) late-time slope of log dp vs log t, model vs field,
closed edge (A, open) and drained edge (B, filled), colour = source, triangles = after stimulation; (b, c) example pairs INJ2-4 -> INJ1-3
and INJ1-1 -> INJ1-3, dp/Q before (blue) and after (red): field (thick), network 27 closed edge (dotted), network 27 drained edge (dashed).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_bnd1_v1.py"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_bnd1_v1"); assert not os.path.exists(STEM + ".png")
D = pd.read_csv(os.path.join(EX, "out", "bnd1", "pairs.csv")); D = D[D.s_field.notna() & D.s_A.notna() & D.s_B.notna()]; S = json.load(open(os.path.join(EX, "out", "bnd1", "summary.json")))
A = np.load(os.path.join(EX, "out", "xh_curves_v1", "c27.npz")); B = np.load(os.path.join(EX, "out", "bnd1", "c27.npz"))
P = pd.read_csv(os.path.join(EX, "out", "fld3", "pairs.csv")).set_index(["source", "obs"])
RAW = {"pre": os.path.join(ROOT, "isc_in", "src", "data", "pre_cri", "preCri", "01_raw files"), "post": os.path.join(ROOT, "isc_in", "src", "data", "post_cri", "postCri", "01_raw files")}
COL = {"inj1p1": "#e66101", "inj1p4": "#2e8b3a", "inj2p4": "#0072B2"}; nm = lambda k: k[:-2].upper() + "-" + k[-1]
def field(camp, src, test, obs):
    suf = "" if camp == "pre" else "_" + test.split("_")[-1]
    for kind in ("inj", "mon"):
        f = os.path.join(RAW[camp], src, f"cri_{src}_{kind}{suf}_bu.txt")
        if os.path.exists(f):
            d = pd.read_csv(f, sep="\t"); c = obs[:4] + "_" + obs[4:]
            if c in d.columns:
                y = pd.Series(d[c].values).rolling(31, center=True, min_periods=1).median().values; t = d.e_time.values.astype(float)
                tb = np.unique(np.round(np.geomspace(1, t.max(), 160))); i = np.clip(np.searchsorted(t, tb), 0, len(t) - 1); yy = y[i].copy(); yy[yy <= 0] = np.nan; return t[i], yy
ST.apply(); W, H = 180.0, 74.0; fig = ST.figure(W, H)
ax = ST.axes(fig, 14, 22, 44, 44)
for _, r in D.iterrows():
    m = "o" if r.epoch == "pre" else "^"
    ax.plot(r.s_field, r.s_A, m, ms=3.6, mfc="white", mec=COL[r.source], mew=0.7); ax.plot(r.s_field, r.s_B, m, ms=3.6, mfc=COL[r.source], mec="white", mew=0.3)
ax.plot([0, 1.1], [0, 1.1], c=ST.INK2, lw=0.7); ax.set_xlim(0, 1.05); ax.set_ylim(0, 1.32); ax.set_xlabel("field late-time slope"); ax.set_ylabel("model late-time slope")
ax.set_title("late-time slope d log Δp / d log t", fontsize=6.8, loc="left", pad=4)
ax.legend(handles=[Line2D([], [], ls="", marker="o", mfc="white", mec=ST.INK2, label="closed edge"), Line2D([], [], ls="", marker="o", mfc=ST.INK2, mec="white", label="drained edge"),
                   Line2D([], [], ls="", marker="^", mfc=ST.INK2, mec="white", label="after stimulation")] + [Line2D([], [], ls="", marker="s", mfc=COL[s], mec="none", label=nm(s)) for s in COL],
          loc="upper left", ncol=2, columnspacing=0.8, fontsize=5.0, handletextpad=0.3, borderaxespad=0.3, labelspacing=0.35)
fig.text(3 / W, 70.5 / H, "a", fontsize=8, fontweight="bold", color=ST.INK)
for j, (src, obs) in enumerate((("inj2p4", "inj1p3"), ("inj1p1", "inj1p3"))):
    bx = ST.axes(fig, 76 + j * 53, 22, 44, 44); test = P.loc[(src, obs), "post_test"]
    for camp, st, col in (("pre", "pre", ST.PRE), ("post", "GK9o2m", ST.POST)):
        q = float(P.loc[(src, obs), "Qpre" if camp == "pre" else "Qpost"]); tf, yf = field(camp, src, test, obs); bx.loglog(tf, yf / q, c=col, lw=1.3)
        t = A[f"{st}|{src}|t"]; qm = float(A[f"{st}|{src}|q_mL_min"])
        for CU, ls in ((A, (0, (1, 1.2))), (B, (0, (3, 1.5)))):
            y = CU[f"{st}|{src}|{obs}"] / qm; y = np.where(y > 0, y, np.nan); bx.loglog(t, y, c=col, lw=0.9, ls=ls)
    bx.set_xlim(10, 3e5); bx.set_ylim(1e-3, 3); bx.set_xlabel("time since injection start (s)")
    if j == 0: bx.set_ylabel("Δp / Q (kPa per mL min⁻¹)")
    else: bx.set_yticklabels([])
    bx.set_title(f"{nm(src)} → {nm(obs)}", fontsize=6.8, loc="left", pad=4)
    fig.text((68 + j * 53) / W, 69 / H, "bc"[j], fontsize=8, fontweight="bold", color=ST.INK)
fig.legend(handles=[Line2D([], [], c=ST.INK2, lw=1.3, label="field"), Line2D([], [], c=ST.INK2, lw=0.9, ls=(0, (1, 1.2)), label="network 27, closed edge"),
                    Line2D([], [], c=ST.INK2, lw=0.9, ls=(0, (3, 1.5)), label="network 27, drained edge"), Line2D([], [], c=ST.PRE, lw=1.3, label="before"), Line2D([], [], c=ST.POST, lw=1.3, label="after")],
           loc="lower left", ncol=5, fontsize=5.6, bbox_to_anchor=(74 / W, 1.5 / H), frameon=False, columnspacing=1.0)
fig.text(14 / W, 4.5 / H, f"median |model − field| slope: closed {S['pre']['median_abs_dslope_A']:.2f} / {S['post']['median_abs_dslope_A']:.2f},\n"
         f"drained {S['pre']['median_abs_dslope_B']:.2f} / {S['post']['median_abs_dslope_B']:.2f} (before / after)", fontsize=5.3, color=ST.INK2, va="center", linespacing=1.3)
ST.save(fig, STEM)
