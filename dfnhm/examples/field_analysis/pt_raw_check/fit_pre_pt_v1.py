"""fit_pre_pt_v1 (28 Dec 2026, DESCRIPTIVE): pre-stimulation pulse tests (January 2017) in the six stimulated intervals, fitted with
the same Python CBP/Neuzil pulse model as fit_post_pt_all_v3, so pre and post are analysed identically (T range: 41-point profile over +-2 log t0, ends interpolated).
Data: isc_in/src/data/pre_pt/pt_<int>_<n>.txt (t [s], dp [kPa], dp/dp0; comma separated).
Per-test compliance and volume from Bernard's prehs_permanent_setup_pt_overview_check.xlsx (postHS_pt.zip): Ceff = c_obs2 and
Vs = v_w, the inputs of his T_jgr_2 values (the pre values used in the paper); logT_jgr2 kept for comparison. rw = 0.073 m.
Differences from the post fits, stated: no .m files exist for these pre fits, so no points are deleted; records longer than 600
points are fitted on 300 log-spaced interpolated points (computing time), shorter ones on all points.
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/fit_pre_pt_v1.py <extracted postHS_pt dir>
Set PT_DRY=1 to check the figure layout without writing outputs."""
import sys, os, re, json, pickle, warnings
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.special import j0, j1, y0, y1
from scipy.optimize import least_squares
import isc_style as ST
warnings.filterwarnings("ignore")
D = Path(sys.argv[1]); STEM = FIG / "fig_pre_pt_v1"; OCSV = OUT / "pre_pt_v1.csv"
DRY = os.environ.get("PT_DRY") == "1"; CACHE = Path("/tmp/pre_pt_cache.pkl")
assert DRY or (not STEM.with_suffix(".png").exists() and not OCSV.exists())
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]; RW, RHOG = 0.073, 1000 * 9.81
O = pd.read_excel(D / "prehs_permanent_setup_pt_overview_check.xlsx", header=0).iloc[1:]
O = O[O.test_id.astype(str).str.match(r"PT_INJ\d\d_\d+$")].copy()
O["test"] = O.test_id.str.replace(r"PT_INJ(\d)(\d)_(\d+)", lambda m: f"pt_inj{m.group(1)}p{m.group(2)}_{m.group(3)}", regex=True)
for c in ("v_w", "c_obs2", "logT_jgr2"): O[c] = pd.to_numeric(O[c], errors="coerce")
O = O.set_index("test")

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
def deriv(t, s, n=30):
    ts = np.logspace(np.log10(t[0]), np.log10(t[-1]), n); ss = np.interp(ts, t, s); lt = np.log(ts)
    return ts[1:-1], -(ss[2:] - ss[:-2]) / (lt[2:] - lt[:-2])

if DRY and CACHE.exists(): rows, curves = pickle.loads(CACHE.read_bytes())
else:
    rows, curves = [], {}
    for iv in IV:
        for f in sorted((FIELD_DATA / "pre_pt").glob(f"pt_{iv}_*.txt")):
            test = f.stem
            if not re.fullmatch(rf"pt_{iv}_\d+", test): continue
            d = np.loadtxt(f, delimiter=","); t, s = d[:, 0], d[:, 2]; m = t > 0; t, s = t[m], s[m]
            if len(t) > 600:
                tf = np.logspace(np.log10(t[0]), np.log10(t[-1]), 300); sf = np.interp(tf, t, s)
            else: tf, sf = t, s
            best = None
            for a0 in (-8.0, -3.0, 0.0):
                r = least_squares(lambda q: cbp(tf / 10 ** q[1], 10 ** q[0]) - sf, x0=[a0, 1.0], bounds=([-12, -3], [2, 6]))
                if best is None or r.cost < best.cost: best = r
            la, lt0 = best.x; sse = 2 * best.cost
            grid = np.linspace(lt0 - 2, lt0 + 2, 41); prof = []
            for g0 in grid:
                rr = least_squares(lambda q: cbp(tf / 10 ** g0, 10 ** q[0]) - sf, x0=[la], bounds=([-12], [2])); prof.append(2 * rr.cost)
            ok = crossing(grid, np.array(prof), 2 * max(sse, 1e-12))
            ce, vs = float(O.loc[test, "c_obs2"]), float(O.loc[test, "v_w"]); rc2 = vs * ce * RHOG / np.pi
            rows.append(dict(interval=iv, test=test, n_fit=len(tf), resampled=len(t) > 600, ceff=ce, vs=vs, log_alpha=la, t0_s=10 ** lt0,
                             logT_fit=np.log10(rc2) - lt0, logT_lo=np.log10(rc2) - ok.max(), logT_hi=np.log10(rc2) - ok.min(),
                             at_edge=bool(ok.max() >= grid[-1] - 1e-9 or ok.min() <= grid[0] + 1e-9), alpha_at_bound=bool(la <= -11.99 or la >= 1.99),
                             rms=float(np.sqrt(sse / len(tf))), logT_jgr2=float(O.loc[test, "logT_jgr2"]), H_first=float(s[0]), t_first=float(t[0]),
                             dp0_kPa=float(d[0, 1] / d[0, 2])))
            tc = np.logspace(np.log10(0.5), np.log10(t[-1]), 150); curves[test] = (t, s, tc, cbp(tc / 10 ** lt0, 10 ** la))
            print(test, f"logT {rows[-1]['logT_fit']:.2f} [{rows[-1]['logT_lo']:.1f},{rows[-1]['logT_hi']:.1f}] jgr2 {rows[-1]['logT_jgr2']:.2f} a {la:.1f} rms {rows[-1]['rms']:.3f}", flush=True)
    if DRY: CACHE.write_bytes(pickle.dumps((rows, curves)))
R = pd.DataFrame(rows); R["dlogT_vs_jgr2"] = R.logT_fit - R.logT_jgr2; R["width"] = R.logT_hi - R.logT_lo

ST.apply(); INK, GREY = "#222222", "#a8a8a8"; CD, CV, CM = "#e66101", "#0072B2", "#222222"
nrow = len(IV); W, Hm = 180, 30 + nrow * 34; fig = ST.figure(W, Hm)
for i, iv in enumerate(IV):
    for j, rr in R[R.interval == iv].reset_index(drop=True).iterrows():
        ax = ST.axes(fig, 12 + j * 34, Hm - 14 - (i + 1) * 34 + 8, 27, 22)
        t, s, tc, sc = curves[rr.test]; td, sd = deriv(t, s); tdc, sdc = deriv(tc, sc)
        ax.plot(t, s, "o", ms=1.6, mfc="white", mec=CD, mew=0.45, zorder=3); ax.plot(td[sd > 0], sd[sd > 0], "+", ms=2.6, mew=0.5, c=CV, zorder=3)
        ax.plot(tc, sc, c=CM, lw=0.9, zorder=4); ax.plot(tdc[sdc > 0], sdc[sdc > 0], c=CM, lw=0.8, ls="--", zorder=4)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set(xlim=(0.5, 3e4), ylim=(3e-3, 1.6)); ax.tick_params(labelsize=5)
        ax.set_xticks([1e0, 1e2, 1e4]); ax.set_yticks([1e-2, 1e-1, 1e0])
        if j > 0: ax.set_yticklabels([])
        if i < nrow - 1: ax.set_xticklabels([])
        flag = " *" if (rr.at_edge or rr.alpha_at_bound) else ""
        ax.set_title(f"{rr.test[3:]}{flag}  Δp₀ {rr.dp0_kPa:.0f} kPa\nfit {rr.logT_fit:.2f} ({rr.logT_lo:.1f}…{rr.logT_hi:.1f})\nJGR {rr.logT_jgr2:.2f}", fontsize=5.2, color=INK, pad=2, linespacing=1.2)
fig.text(0.012, 0.5, "$H/H_0$,  −d$H$/dln$t$", rotation=90, fontsize=6.5, va="center", ha="left", color=INK)
fig.text(0.5, 0.06, "time since shut-in (s)", fontsize=6.5, ha="center", color=INK)
fig.text(0.5, 0.03, "pre-stimulation (Jan 2017); log T in m²/s; range = misfit within 2× minimum; * = range hits search edge or α at bound", fontsize=5.0, ha="center", color=INK)
h = [L([], [], ls="", marker="o", ms=3, mfc="white", mec=CD, mew=0.6, label="data $H/H_0$"), L([], [], ls="", marker="+", ms=4, c=CV, label="data −d$H$/dln$t$"),
     L([], [], c=CM, lw=1.0, label="pulse model"), L([], [], c=CM, lw=0.9, ls="--", label="model derivative")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=4, fontsize=5.6, handlelength=1.8, columnspacing=1.0)
prob = ST.check(fig); print("layout problems:", prob)
if not DRY and not prob:
    R.to_csv(OCSV, index=False, encoding="utf-8"); ST.save(fig, str(STEM))
print(R[["test", "logT_fit", "logT_lo", "logT_hi", "logT_jgr2", "log_alpha", "rms", "n_fit"]].round(2).to_string())
