"""Absolute T, S, D before and after stimulation (DESCRIPTIVE use of pre-registered outputs, 21 Dec 2026; approved by Bernard 15:20).
Before: Theis fit of the before record in its own derivative-based window (XR sensitivity S4, out/xr/pairs_S4.csv, quality A or B).
After: before x 10^(CS change) (out/cs/pairs_main.csv, usable pairs). Check: separate Theis fit of the after record (XR S4, A or B).
No new fit, no rule change. usage (repository root): python3 dfnhm/examples/field_analysis/xhole_shift/cs_absolute.py <fig out stem>"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); sys.path.insert(0, os.path.join(HERE, "..", "xhole_refit")); import isc_style as S, xr
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy import stats
R = xr.ROOT; O = f"{R}/out/cs_abs"; os.makedirs(O, exist_ok=True); EXIST = os.path.exists(f"{O}/absolute.csv"); OUT = sys.argv[1]
S4 = pd.read_csv(f"{R}/out/xr/pairs_S4.csv"); CS = pd.read_csv(f"{R}/out/cs/pairs_main.csv"); CS = CS[CS.usable]
M = CS[["source", "obs", "r", "dlogT", "dlogS", "dlogD", "shape"]].merge(S4[["source", "obs", "q_pre", "q_post", "T_pre", "S_pre", "D_pre", "T_post", "S_post", "D_post", "wts_pre", "wte_pre"]], on=["source", "obs"], how="left")
M["before_ok"] = M.q_pre.isin(["A", "B"]); M["after_fit_ok"] = M.q_post.isin(["A", "B"])
for p in ("T", "S", "D"):
    M[f"log{p}_before"] = np.where(M.before_ok, np.log10(M[f"{p}_pre"]), np.nan); M[f"log{p}_after"] = M[f"log{p}_before"] + M[f"dlog{p}"]
    M[f"log{p}_after_fit"] = np.where(M.after_fit_ok, np.log10(M[f"{p}_post"]), np.nan)
M["tc_before_s"] = M.r ** 2 / (4 * 10 ** M.logD_before); M["tc_after_s"] = M.r ** 2 / (4 * 10 ** M.logD_after)
if EXIST:   # never overwrite: an existing table must be identical to the recomputed one, then only the figure is drawn
    old = pd.read_csv(f"{O}/absolute.csv"); pd.testing.assert_frame_equal(old, pd.read_csv(pd.io.common.StringIO(M.to_csv(index=False)))); print("existing table identical")
else: M.to_csv(f"{O}/absolute.csv", index=False)
B = M[M.before_ok]
info = dict(n_cs_usable=int(len(M)), n_with_before=int(len(B)), n_with_after_fit=int((B.after_fit_ok).sum()))
for p in ("T", "S", "D"):
    c = B[B.after_fit_ok]; d = c[f"log{p}_after_fit"] - c[f"log{p}_after"]
    info[p] = dict(before_median=float(B[f"log{p}_before"].median()), before_range=[float(B[f"log{p}_before"].min()), float(B[f"log{p}_before"].max())],
                   after_median=float(B[f"log{p}_after"].median()), after_range=[float(B[f"log{p}_after"].min()), float(B[f"log{p}_after"].max())],
                   check_n=int(len(c)), check_median_diff=float(d.median()) if len(c) else None, check_rho=float(stats.spearmanr(c[f"log{p}_after_fit"], c[f"log{p}_after"]).statistic) if len(c) >= 4 else None)
if not EXIST: json.dump(info, open(f"{O}/absolute.json", "w"), indent=1)
S.apply(); fig = S.figure(180, 72); SRC = B.source.value_counts().index.tolist(); col = {s: S.QUAL[i] for i, s in enumerate(SRC)}; nm = lambda k: k[:-2].upper() + "-" + k[-1]
for j, (p, lab, un) in enumerate((("T", "log T", "m² s⁻¹"), ("S", "log S", "–"), ("D", "log D", "m² s⁻¹"))):
    ax = S.axes(fig, 17 + j * 58, 18, 40, 40); x = B[f"log{p}_before"]; y = B[f"log{p}_after"]; yf = B[f"log{p}_after_fit"]
    lo, hi = np.nanmin(np.r_[x, y, yf]) - 0.3, np.nanmax(np.r_[x, y, yf]) + 0.3; ax.plot([lo, hi], [lo, hi], c=S.SPC, lw=0.7)
    for k, r in B.iterrows():
        if np.isfinite(yf[k]): ax.plot([x[k]] * 2, [y[k], yf[k]], c=col[r.source], lw=0.5, alpha=0.6)
        ax.plot(x[k], y[k], "o", ms=3.2, mfc=col[r.source], mec="white", mew=0.4, zorder=4)
        if np.isfinite(yf[k]): ax.plot(x[k], yf[k], "o", ms=4.6, mfc="white", mec=col[r.source], mew=0.7, zorder=3)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_xlabel(f"{lab} before ({un})"); ax.set_ylabel(f"{lab} after ({un})")
    ax.xaxis.set_major_locator(plt.MaxNLocator(4)); ax.yaxis.set_major_locator(plt.MaxNLocator(4))
    for s_ in ax.spines.values(): s_.set_visible(True)
    S.letter(ax, "abc"[j], dx_mm=-13)
h = [L([], [], ls="", marker="o", ms=3.4, mfc=col[s], mec="white", label=nm(s)) for s in SRC] + \
    [L([], [], ls="", marker="o", ms=3.4, mfc=S.INK2, mec="white", label="before × curve shift"), L([], [], ls="", marker="o", ms=3.4, mfc="white", mec=S.INK2, label="separate after fit")]
fig.legend(handles=h, loc="lower left", ncol=6, fontsize=6, bbox_to_anchor=(14 / 180, 0.0), columnspacing=1.2, markerscale=1.4)
S.save(fig, OUT); print(json.dumps(info, indent=1))
