"""v2 (23 Dec 2026): y range limited to 4 decades below the panel maximum (v1: one near-zero sample stretched INJ1-4 -> PRP1-3 to 1e-19);
note moved into the empty panel slots. Original v1 docstring:
Figure (22-23 Dec 2026; descriptive): the tunnel-free field data that condition the step-2 models. For the 33 pre-stimulation pairs
whose Theis fit in the boundary-free window counts (out/windows/pairs.csv, tag windows-results-20261222): rate-normalised pressure before
(blue) and after (red) stimulation, the boundary-free window (shaded = before; bar = after), the onsets, and the Theis fit before
(the T and S targets). Records processed with windows_lib.process exactly as in windows.py (amendment-1 raw records).
usage (from dfnhm/examples): python3 field_analysis/windows/fig_windows_targets_v1.py -> figures_out/paper/fig_windows_targets_v1.png/.pdf"""
import os, sys, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); os.chdir(EX)
for p in (EX, os.path.join(EX, "field_analysis"), os.path.join(EX, "field_analysis", "windows"), os.path.dirname(EX)): sys.path.insert(0, p)
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1")
ROOT = os.path.abspath(os.path.join(EX, "..", "..")); STEM = os.path.join(ROOT, "figures_out", "paper", "fig_windows_targets_v2"); assert not os.path.exists(STEM + ".png")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import isc_style as S, fld3 as F3, windows_lib as WL
from dfnhm import derivfit as DF
D = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")).set_index(["source", "obs"])
D = D[D.theis_pre_ok == True].sort_values(["source", "obs"]).reset_index(drop=True)
NM = lambda s: s[:3].upper() + s[3] + "-" + s[-1]
CACHE = {}
def rec(camp, src, test, ob):
    k = (camp, src, test)
    if k not in CACHE: CACHE[k] = F3.load(camp, src, test)
    return CACHE[k][ob]
S.apply(); W, H = 180, 196; fig = S.figure(W, H); NC = 6; w, h = 21.5, 19.5; x0, px, y0, py = 13.0, 28.0, 164.0, 29.0
for i, r in D.iterrows():
    f = P.loc[(r.source, r.obs)]; ax = S.axes(fig, x0 + (i % NC) * px, y0 - (i // NC) * py, w, h)
    for c, test, Q, sg, col in (("pre", r.source, f.Qpre, f.pre_sigma, S.PRE), ("post", f.post_test, f.Qpost, f.post_sigma, S.POST)):
        if not np.isfinite(r[f"ton_{c}"]): continue
        t, x = rec(c, r.source, test, r.obs); R = WL.process(t, x, Q, sg, r.tstar); ok = R["pb"] > 0
        tb, pb = R["tb"][ok], R["pb"][ok]; inw = (tb >= r[f"ton_{c}"]) & (tb <= r[f"tend_{c}"])
        ax.loglog(tb, pb, "-", color=col, lw=0.5, alpha=0.35, zorder=3); ax.loglog(tb[inw], pb[inw], "-", color=col, lw=1.1, zorder=4)
        ax.plot(r[f"ton_{c}"], np.interp(np.log(r[f"ton_{c}"]), np.log(tb), pb), "o", ms=2.2, mfc="white", mec=col, mew=0.6, zorder=5)
        if c == "pre":
            ax.axvspan(r.ton_pre, r.tend_pre, color=S.PRE, alpha=0.08, lw=0, zorder=1)
            tf = np.geomspace(r.ton_pre, r.tend_pre, 60); ax.loglog(tf, DF.model(tf, r.theis_pre_C, r.theis_pre_tc, 2.0), "--", color=S.INK, lw=0.7, zorder=6)
    ylo, yhi = ax.get_ylim(); ylo = max(ylo, yhi * 1e-4); ax.set_ylim(ylo, yhi * 1.6)
    if np.isfinite(r.ton_post): ax.plot([r.ton_post, r.tend_post], [yhi * 1.25] * 2, "-", color=S.POST, lw=1.4, solid_capstyle="butt", zorder=5)
    ax.set_xlim(5, r.tstar * 1.3); ax.tick_params(labelsize=5.2, pad=1.2, length=1.8); ax.minorticks_off(); ax.set_xticks([t for t in (1e1, 1e3, 1e5) if t < r.tstar * 1.3])
    ax.set_title(f"{NM(r.source)} → {NM(r.obs)}" + ("  (held out)" if r.heldout else ""), fontsize=5.6, color=S.INK, pad=2, loc="left")
fig.text(0.5 * (x0 + (NC - 1) * px + w) / W, 4.5 / H, "time since injection start (s)", ha="center", fontsize=7, color=S.INK)
fig.text(3.0 / W, (y0 - 2.5 * py + h / 2) / H, "rate-normalised pressure (kPa per mL/min)", rotation=90, va="center", fontsize=7, color=S.INK)
lg = fig.add_axes([0, 0, 1, 1], facecolor="none"); lg.axis("off"); lg.set_xticks([]); lg.set_yticks([])
lg.legend([Line2D([], [], color=S.PRE, lw=1.1), Line2D([], [], color=S.POST, lw=1.1), Patch(fc=S.PRE, alpha=0.15, ec="none"), Line2D([], [], color=S.POST, lw=1.4),
           Line2D([], [], ls="--", color=S.INK, lw=0.7), Line2D([], [], ls="", marker="o", ms=3, mfc="white", mec=S.INK)],
          ["before stimulation", "after stimulation", "window before (bold: inside)", "window after", "Theis fit before (T, S targets)", "onset"],
          loc="upper left", bbox_to_anchor=(x0 / W, 1 - 2.0 / H), ncol=6, frameon=False, fontsize=6, handlelength=1.8, columnspacing=1.2)
fig.text((x0 + 3 * px) / W, (y0 - 5 * py + h) / H, "33 pre-stimulation pairs whose Theis fit in the\nboundary-free window counts (the T and S targets\nof step 2; onsets and response classes are\ntargets for all responding pairs).\n\nFaint = outside the window. Windows end at the\ntunnel arrival or at the record end. Held-out\npairs (PRP observers) are not fitted; they test\nthe calibration.",
         fontsize=6, color=S.INK2, va="top")
S.save(fig, STEM)
