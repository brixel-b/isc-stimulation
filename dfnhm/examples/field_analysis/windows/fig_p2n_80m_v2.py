"""v2 (23 Dec 2026): limit labels in d, e moved above the panels (v1: they sat on the bars). Original v1 docstring:
Figure (23 Dec 2026; descriptive): step-2 (P2N) M-B results at the 80 m domain (tag p2n-80m-results-20261223).
Best start per admissible network (32, 33, 40, 41, 42, 50) re-evaluated here with p2n_core (same code and calibration as on Hetzner).
(a-c) model vs field for log onset, log T, log S (median over the 6 networks, bars = range), fitted and held-out pairs;
(d) held-out RMS and (e) share of target pairs whose model edge acts before the field window end, per network, with the registered limits;
(f-h) field vs model records for three pairs.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_p2n_80m_v1.py -> figures_out/paper/fig_p2n_80m_v1.png/.pdf"""
import os, sys, json, glob, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, os.path.join(EX, "field_analysis"), os.path.dirname(EX)]
ROOT = os.path.abspath(os.path.join(EX, "..", "..")); STEM = os.path.join(ROOT, "figures_out", "paper", "fig_p2n_80m_v2"); assert not os.path.exists(STEM + ".png")
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1")
import p2n_core as C
O = os.path.join(EX, "out", "p2n", "mb"); cal = json.load(open(os.path.join(O, "2a_choice.json"))); S = json.load(open(os.path.join(O, "summary.json")))
I = C.setup_env("mb", cal, 80)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import isc_style as ST, fld3 as F3, windows_lib as WL
SEEDS = [32, 33, 40, 41, 42, 50]; EX3 = [("inj1p4", "inj2p4"), ("inj2p4", "prp3p2"), ("inj1p1", "prp1p1")]
FE, CU = {}, {}
for sd in SEEDS:
    b = min([json.load(open(f)) for f in glob.glob(os.path.join(O, "2b", f"fit_r{sd}_s*.json"))], key=lambda r: r["cost"]); x = np.array(b["x"])
    M = C.Model(I, sd); FE[sd] = M.features(x); sim = M.fw.simulate(x[:9], x[9:18], 0.0, False, EX3)
    CU[sd] = {p: (t[t > 0], dp[t > 0] / M.q[p[0]]) for p, (t, dp, Q, rr) in sim.items()}
    avail = M.pairs
rows = [(p, k, y, False) for p, k, y in C.rows(False, avail)] + [(p, k, y, True) for p, k, y in C.rows(True, avail)]
NM = lambda s: s[:3].upper() + s[3] + "-" + s[-1]
ST.apply(); W, H = 180, 184; fig = ST.figure(W, H); KIND = [("log_ton", "log onset (s)"), ("logT", "log T (m²/s)"), ("logS", "log S (–)")]
for i, (k, lab) in enumerate(KIND):
    ax = ST.axes(fig, 16 + i * 57, 128, 42, 42); allv = []
    for p, kk, y, ho in rows:
        if kk != k: continue
        v = np.array([FE[s][p][k] for s in SEEDS if p in FE[s]], float); v = v[np.isfinite(v)]
        if not len(v): continue
        m = np.median(v); allv += [y, m]
        ax.plot([y, y], [v.min(), v.max()], "-", color=ST.INK2 if ho else ST.MODEL["M-B"], lw=0.5, alpha=0.7, zorder=2)
        ax.plot(y, m, "o", ms=3.2, mfc="white" if ho else ST.MODEL["M-B"], mec=ST.INK if ho else ST.MODEL["M-B"], mew=0.7, zorder=3)
    lo, hi = np.nanmin(allv) - 0.3, np.nanmax(allv) + 0.3
    ax.fill_between([lo, hi], [lo - 0.35, hi - 0.35], [lo + 0.35, hi + 0.35], color="#e8e8e8", lw=0, zorder=0)
    ax.plot([lo, hi], [lo, hi], "-", color=ST.SPC, lw=0.7, zorder=1); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
    ax.set_xlabel(f"field {lab}"); ax.set_ylabel(f"model {lab}"); ST.letter(ax, "abc"[i], dx_mm=-12)
fig.legend([Line2D([], [], ls="", marker="o", ms=4, mfc=ST.MODEL["M-B"], mec=ST.MODEL["M-B"]), Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=ST.INK),
            Line2D([], [], color="#e8e8e8", lw=5)], ["fitted pairs (median of 6 networks; bar = range)", "held-out pairs", "1:1 ± 0.35 log (error floor)"],
           loc="upper left", bbox_to_anchor=(16 / W, 1 - 1.0 / H), ncol=3, frameon=False, fontsize=6.2, handlelength=1.6)
xs = np.arange(len(SEEDS))
ax = ST.axes(fig, 16, 78, 50, 34); v = [S["heldout_rms"][str(s)] for s in SEEDS]
ax.bar(xs, v, width=0.6, color=[ST.MODEL["M-B"] if q <= 1.5 else "#c9b3d6" for q in v], zorder=2)
ax.axhline(1.5, color=ST.POST, lw=0.8, ls="--", zorder=3); ax.axhline(1.2, color=ST.INK2, lw=0.6, ls=":", zorder=3)
ax.set_title("dashed: limit (b) 1.5    dotted: best networks ≤ 1.2\ndark: passes (b)", fontsize=5.8, color=ST.INK2, loc="left", pad=3)
ax.set_xticks(xs); ax.set_xticklabels([str(s) for s in SEEDS]); ax.set_xlabel("network"); ax.set_ylabel("held-out RMS"); ax.set_ylim(0, 2.4); ST.letter(ax, "d", dx_mm=-12)
ax = ST.axes(fig, 84, 78, 50, 34); v = [100 * S["boundary_early_share"][str(s)] for s in SEEDS]
ax.bar(xs, v, width=0.6, color=[ST.MODEL["M-B"] if q <= 10 else "#c9b3d6" for q in v], zorder=2); ax.axhline(10, color=ST.POST, lw=0.8, ls="--", zorder=3)
ax.set_title("dashed: limit (c) 10 %\ndark: passes (c)", fontsize=5.8, color=ST.INK2, loc="left", pad=3)
ax.set_xticks(xs); ax.set_xticklabels([str(s) for s in SEEDS]); ax.set_xlabel("network"); ax.set_ylabel("edge acts in window (%)"); ax.set_ylim(0, 45); ST.letter(ax, "e", dx_mm=-12)
fig.text(140 / W, 112 / H, "Registered readings (M-B, 80 m)\n\n(a) networks: 6 of 10 — fail\n(b) held-out RMS median 1.60 — fail\n     class κ median 0.81 — pass\n(c) edge in window 33 % — fail\n\nNot accepted → registered\nrerun at 160 m.\nv15: 0 admissible networks.",
         fontsize=6.2, color=ST.INK, va="top")
WP = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")).set_index(["source", "obs"]); P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")).set_index(["source", "obs"])
for i, p in enumerate(EX3):
    ax = ST.axes(fig, 16 + i * 57, 12, 42, 40); f = P.loc[p]; w = WP.loc[p]
    t, xr = F3.load("pre", p[0], p[0])[p[1]]; R = WL.process(t, xr, f.Qpre, f.pre_sigma, f.tstar); ok = R["pb"] > 0
    for s in SEEDS:
        tm, pm = CU[s][p]; okm = pm > 0; ax.loglog(tm[okm], pm[okm], "-", color=ST.MODEL["M-B"], lw=0.6, alpha=0.6, zorder=2)
    ax.loglog(R["tb"][ok], R["pb"][ok], "-", color=ST.INK, lw=1.2, zorder=3)
    if np.isfinite(w.ton_pre): ax.axvspan(w.ton_pre, w.tend_pre, color=ST.PRE, alpha=0.08, lw=0, zorder=1)
    ylo = np.nanmax(R["pb"][ok]) * 1e-3; ax.set_ylim(ylo, np.nanmax(R["pb"][ok]) * 3); ax.set_xlim(5, f.tstar * 1.3)
    ax.set_title(f"{NM(p[0])} → {NM(p[1])}" + ("  (held out)" if p[1].startswith("prp") else ""), fontsize=6.2, loc="left", pad=2)
    ax.set_xlabel("time (s)"); ax.set_ylabel("p / Q (kPa per mL/min)" if i == 0 else ""); ST.letter(ax, "fgh"[i], dx_mm=-12)
fig.legend([Line2D([], [], color=ST.INK, lw=1.2), Line2D([], [], color=ST.MODEL["M-B"], lw=0.8), Line2D([], [], color=ST.PRE, alpha=0.2, lw=5)],
           ["field, before stimulation", "model, 6 networks (best fits)", "boundary-free field window"],
           loc="upper left", bbox_to_anchor=(16 / W, 63 / H), ncol=3, frameon=False, fontsize=6.2, handlelength=1.6)
ST.save(fig, STEM)
