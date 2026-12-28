"""fit_post_pt_all_v4 (28 Dec 2026, DESCRIPTIVE; v4 = v3 with a finer T-range profile (41 points, ends interpolated) to match
fit_pre_pt_v1; best fits asserted equal to v1. Set PT_DRY=1 to check the layout without writing): all post-stimulation pulse tests (March 2017) in the six stimulated intervals,
fitted with the CBP/Neuzil pulse solution re-implemented in Python (same model as fig_inj1p1_post_pt_v4).
Test settings (Ceff, Vs, rw, deleted points, fit on all points or on 29 log-resampled points) are parsed from Bernard's hytool
scripts matlab/process_<test>.m in postHS_pt.zip; hytool T (trans_1) from posths_pt_summary.txt for comparison.
For each test: best fit (alpha, t0), T = rc^2/t0 with rc^2 = Vs Ceff rho g / pi, and the range of log T over which the misfit
(alpha re-optimized) stays within 2x the minimum, as a measure of how well T is constrained; fraction of the pulse already
gone at the first 1 Hz sample (1 s).
usage (from the repository root):
  python3 -I dfnhm/examples/field_analysis/pt_raw_check/fit_post_pt_all_v4.py <extracted postHS_pt dir>"""
import sys, re, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.special import j0, j1, y0, y1
from scipy.optimize import least_squares
import isc_style as ST, os, pickle
DRY = os.environ.get("PT_DRY") == "1"; CACHE = Path("/tmp/post_pt_all_v4_cache.pkl")

D = Path(sys.argv[1]); STEM = FIG / "fig_post_pt_all_v4"; OCSV = OUT / "post_pt_all_v4.csv"
assert not STEM.with_suffix(".png").exists() and not OCSV.exists()
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
RHOG = 1000 * 9.81
SUM = pd.read_csv(D / "posths_pt_summary.txt", sep="\t", encoding="utf-8"); SUM.columns = [c.strip() for c in SUM.columns]
SUM = SUM.set_index("test")

def parse_m(path):
    src = "\n".join(l for l in path.read_text(encoding="utf-8", errors="replace").replace("\r", "").splitlines() if not l.strip().startswith("%"))
    g = lambda k: float(re.search(rf"{k}\s*=\s*([0-9.eE+-]+)", src).group(1))
    dels = [int(x) for x in re.findall(r"^\s*t\((\d+)\)\s*=\s*\[\]", src, re.M)]
    fit_rs = bool(re.search(r"fit\('nsl',\s*p,\s*ts,\s*ss\)", src))
    return dict(rw=g("rw"), ceff=g("Ceff"), vs=g("Vs"), dels=dels, resample=fit_rs)

def crossing(g, p, thr):  # log t0 interval where the profile misfit stays <= thr, ends interpolated linearly
    i0 = int(np.argmin(p)); lo = i0
    while lo > 0 and p[lo - 1] <= thr: lo -= 1
    hi = i0
    while hi < len(g) - 1 and p[hi + 1] <= thr: hi += 1
    a = g[lo] if lo == 0 else g[lo - 1] + (thr - p[lo - 1]) * (g[lo] - g[lo - 1]) / (p[lo] - p[lo - 1])
    b = g[hi] if hi == len(g) - 1 else g[hi] + (thr - p[hi]) * (g[hi + 1] - g[hi]) / (p[hi + 1] - p[hi])
    return np.array([a, b])
LU = np.linspace(-30, 8, 1600); U = np.exp(LU)
def cbp(t, a):
    f = (U * j0(U) - 2 * a * j1(U)) ** 2 + (U * y0(U) - 2 * a * y1(U)) ** 2
    return (8 * a / np.pi ** 2) * np.trapezoid(np.exp(-np.outer(t, U ** 2) / a) / f, LU, axis=1)
def logsample(t, s, n=30):
    ts = np.logspace(np.log10(t[0]), np.log10(t[-1]), n); return ts[:n - 1], np.interp(ts, t, s)[:n - 1]
def deriv(t, s, n=30):
    ts = np.logspace(np.log10(t[0]), np.log10(t[-1]), n); ss = np.interp(ts, t, s); lt = np.log(ts)
    return ts[1:-1], -(ss[2:] - ss[:-2]) / (lt[2:] - lt[:-2])

rows, curves = [], {}
if DRY and CACHE.exists(): rows, curves = pickle.loads(CACHE.read_bytes()); IVLOOP = []
else: IVLOOP = IV
for iv in IVLOOP:
    for mf in sorted((D / "matlab").glob(f"process_{iv}_*.m")):
        test = mf.stem.replace("process_", "pt_"); P = parse_m(mf)
        d = np.loadtxt(D / "_dp input" / iv / f"{test}.txt"); t, s = d[:, 0], d[:, 2]; m = t > 0; t, s = t[m], s[m]
        for k in P["dels"]: t, s = np.delete(t, k - 1), np.delete(s, k - 1)     # sequential MATLAB deletions (1-based)
        tf, sf = logsample(t, s) if P["resample"] else (t, s)
        best = None
        for a0 in (-8.0, -3.0, 0.0):                                              # a few starts; keep the best
            r = least_squares(lambda q: cbp(tf / 10 ** q[1], 10 ** q[0]) - sf, x0=[a0, 0.5], bounds=([-12, -3], [2, 5]))
            if best is None or r.cost < best.cost: best = r
        la, lt0 = best.x; sse = 2 * best.cost
        grid = np.linspace(lt0 - 2, lt0 + 2, 41); prof = []
        for g0 in grid:
            rr = least_squares(lambda q: cbp(tf / 10 ** g0, 10 ** q[0]) - sf, x0=[la], bounds=([-12], [2])); prof.append(2 * rr.cost)
        ok = crossing(grid, np.array(prof), 2 * max(sse, 1e-12))
        rc2 = P["vs"] * P["ceff"] * RHOG / np.pi; logT = np.log10(rc2) - lt0
        h1 = float(s[t >= 1][0]) if np.any(t >= 1) else np.nan
        rows.append(dict(interval=iv, test=test, n_fit=len(tf), resample=P["resample"], deleted=" ".join(map(str, P["dels"])), ceff=P["ceff"], vs=P["vs"],
                         log_alpha=la, t0_s=10 ** lt0, logT_fit=logT, logT_lo=np.log10(rc2) - ok.max(), logT_hi=np.log10(rc2) - ok.min(),
                         at_edge=bool(ok.max() >= grid[-1] - 1e-9 or ok.min() <= grid[0] + 1e-9), alpha_at_bound=bool(la <= -11.99 or la >= 1.99),
                         rms=float(np.sqrt(sse / len(tf))), logT_hytool=float(np.log10(SUM.loc[test, "trans_1"])), H_at_1s=h1, dp0_kPa=float(d[0, 1])))
        tc = np.logspace(-1, np.log10(t[-1]), 150); curves[test] = (t, s, tc, cbp(tc / 10 ** lt0, 10 ** la))
        print(test, f"logT {logT:.2f} [{rows[-1]['logT_lo']:.1f},{rows[-1]['logT_hi']:.1f}] hytool {rows[-1]['logT_hytool']:.2f} a {la:.1f} rms {rows[-1]['rms']:.3f} H1s {h1:.2f}", flush=True)
if DRY: CACHE.write_bytes(pickle.dumps((rows, curves)))
R = pd.DataFrame(rows); R["dlogT_vs_hytool"] = R.logT_fit - R.logT_hytool; R["width"] = R.logT_hi - R.logT_lo
V1 = pd.read_csv(OUT / "post_pt_all_v1.csv"); assert np.allclose(V1.logT_fit, R.logT_fit) and True

ST.apply(); INK, GREY = "#222222", "#a8a8a8"; CD, CV, CM = "#e66101", "#0072B2", "#222222"
ncol = 5; nrow = len(IV); W, Hm = 180, 30 + nrow * 34
fig = ST.figure(W, Hm)
for i, iv in enumerate(IV):
    sub = R[R.interval == iv].reset_index(drop=True)
    for j, rr in sub.iterrows():
        ax = ST.axes(fig, 12 + j * 34, Hm - 14 - (i + 1) * 34 + 8, 27, 22)
        t, s, tc, sc = curves[rr.test]; m1 = t >= 1.0; td, sd = deriv(t[m1], s[m1]); tdc, sdc = deriv(tc, sc)
        ax.plot(t, s, "o", ms=1.8, mfc="white", mec=CD, mew=0.5, zorder=3); ax.plot(td[sd > 0], sd[sd > 0], "+", ms=2.6, mew=0.5, c=CV, zorder=3)
        ax.plot(tc, sc, c=CM, lw=0.9, zorder=4); ax.plot(tdc[sdc > 0], sdc[sdc > 0], c=CM, lw=0.8, ls="--", zorder=4)
        ax.axvspan(0.08, 1.0, color=GREY, alpha=0.18, lw=0, zorder=0)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set(xlim=(0.08, 2e3), ylim=(3e-3, 1.6)); ax.tick_params(labelsize=5)
        ax.set_xticks([1e-1, 1e1, 1e3]); ax.set_yticks([1e-2, 1e-1, 1e0])
        if j > 0: ax.set_yticklabels([])
        if i < nrow - 1: ax.set_xticklabels([])
        flag = " *" if (rr.at_edge or rr.alpha_at_bound) else ""
        ax.set_title(f"{rr.test[3:]}{flag}\nfit {rr.logT_fit:.2f} ({rr.logT_lo:.1f}…{rr.logT_hi:.1f})\nhytool {rr.logT_hytool:.2f}", fontsize=5.2, color=INK, pad=2, linespacing=1.2)
fig.text(0.012, 0.5, "$H/H_0$,  −d$H$/dln$t$", rotation=90, fontsize=6.5, va="center", ha="left", color=INK)
fig.text(0.5, 0.06, "time since shut-in (s)", fontsize=6.5, ha="center", color=INK)
h = [L([], [], ls="", marker="o", ms=3, mfc="white", mec=CD, mew=0.6, label="data $H/H_0$"), L([], [], ls="", marker="+", ms=4, c=CV, label="data −d$H$/dln$t$ (t ≥ 1 s)"),
     L([], [], c=CM, lw=1.0, label="pulse model"), L([], [], c=CM, lw=0.9, ls="--", label="model derivative"),
     matplotlib.patches.Patch(color=GREY, alpha=0.3, label="before first 1 Hz sample")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=5, fontsize=5.6, handlelength=1.8, columnspacing=1.0)
fig.text(0.5, 0.03, "log T in m²/s; range = misfit within 2× minimum; * = range hits search edge or α at bound", fontsize=5.0, ha="center", color=INK)
prob = ST.check(fig); print("layout problems:", prob)
if not DRY and not prob:
    R.to_csv(OCSV, index=False, encoding="utf-8"); ST.save(fig, str(STEM))
print(R[["test", "logT_fit", "logT_lo", "logT_hi", "logT_hytool", "log_alpha", "rms", "H_at_1s"]].round(2).to_string())
