"""fig_inj1p1_post_pt_v3 (28 Dec 2026, DESCRIPTIVE; v2 drew a spurious data derivative between the 0.1 s and 1 s samples, where
log-resampling only interpolates two points; data derivative now starts at 1 s; note box moved lower left. Fits unchanged from v2): the three post-stimulation pulse tests in INJ1.P1 (o, a, b; March 2017) with
the pulse-test model, re-implemented in Python from Bernard's hytool scripts (matlab/process_inj1p1_{o,a,b}.m in postHS_pt.zip).
Model: Cooper-Bredehoeft-Papadopulos / Neuzil (1982) pulse solution (hytool 'nsl'),
  H/H0 = (8a/pi^2) int_0^inf exp(-b u^2/a) / (u f(u)) du,  f = [u J0 - 2a J1]^2 + [u Y0 - 2a Y1]^2,  b = t/t0,
  a = rw^2 S / rc^2,  rc^2 = Vs Ceff rho g / pi (effective, compliance-based),  T = rc^2 / t0.
Same data handling as the .m files: column 3 (normalized pressure), t > 0, the same points deleted (o: rows 3 and 5; a, b: row 2),
fit on 30 log-spaced interpolated points (first 29) for a and b and on all points for o, least squares on H/H0.
rw = 0.073 m, Vs = 0.11 m3, Ceff per test from the .m files (o 1.6e-8, a 5.3e-9, b 9.9e-9 Pa-1).
Hytool's optimizer and integration differ from this one, so fitted values are compared with Bernard's trans_1, not assumed equal.
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/fig_inj1p1_post_pt_v3.py <extracted postHS_pt dir>"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.special import j0, j1, y0, y1
from scipy.optimize import least_squares
import isc_style as ST

D = Path(sys.argv[1]) / "_dp input" / "inj1p1"; STEM = FIG / "fig_inj1p1_post_pt_v3"; JOUT = OUT / "inj1p1_post_pt_v3.json"
assert not STEM.with_suffix(".png").exists() and not JOUT.exists()
RW, VS, RHOG = 0.073, 0.11, 1000 * 9.81
TESTS = {"o": dict(ceff=1.6e-8, delete=[2, 3], resample=False, trans_1=2.9e-6),   # MATLAB t(3)=[] then t(4)=[] -> rows 3 and 5
         "a": dict(ceff=5.3e-9, delete=[1], resample=True, trans_1=5.8e-6),
         "b": dict(ceff=9.9e-9, delete=[1], resample=True, trans_1=1.4e-5)}
LU = np.linspace(-30, 8, 6000); U = np.exp(LU)
def cbp(t, a):
    f = (U * j0(U) - 2 * a * j1(U)) ** 2 + (U * y0(U) - 2 * a * y1(U)) ** 2
    g = np.exp(-np.outer(t, U ** 2) / a) / f          # integrand * u (d ln u)
    return (8 * a / np.pi ** 2) * np.trapezoid(g, LU, axis=1)
def logsample(t, s, n=30):
    ts = np.logspace(np.log10(t[0]), np.log10(t[-1]), n); return ts[:n - 1], np.interp(ts, t, s)[:n - 1]
def deriv(t, s, n=30):  # -dH/dln t on log-resampled data (as hytool ldiffs on -s)
    ts = np.logspace(np.log10(t[0]), np.log10(t[-1]), n); ss = np.interp(ts, t, s); lt = np.log(ts)
    d = -(ss[2:] - ss[:-2]) / (lt[2:] - lt[:-2]); return ts[1:-1], d

ST.apply(); INK, GREY = "#222222", "#a8a8a8"; CD, CM, CV = "#e66101", "#222222", "#0072B2"
fig = ST.figure(180, 66); axs = [ST.axes(fig, 14 + i * 57, 15, 47, 42) for i in range(3)]
res = {}
for ax, (k, P) in zip(axs, TESTS.items()):
    d = np.loadtxt(D / f"pt_inj1p1_{k}.txt"); t, s = d[:, 0], d[:, 2]; m = t > 0; t, s = t[m], s[m]
    t, s = np.delete(t, P["delete"]), np.delete(s, P["delete"])
    tf, sf = logsample(t, s) if P["resample"] else (t, s)
    r = least_squares(lambda q: cbp(tf / 10 ** q[1], 10 ** q[0]) - sf, x0=[-3.0, 0.0], bounds=([-12, -3], [1, 4]), x_scale=[1, 1])
    a, t0 = 10 ** r.x[0], 10 ** r.x[1]
    # profile of the misfit in t0 (alpha re-optimized) to show how well t0, hence T, is constrained
    grid = np.linspace(r.x[1] - 1.5, r.x[1] + 1.5, 31); prof = []
    for lt0 in grid:
        rr = least_squares(lambda q: cbp(tf / 10 ** lt0, 10 ** q[0]) - sf, x0=[r.x[0]], bounds=([-12], [1])); prof.append(float(np.sum(rr.fun ** 2)))
    prof = np.array(prof); ok = grid[prof <= 2 * prof.min()]
    rc2 = VS * P["ceff"] * RHOG / np.pi; T = rc2 / t0
    res[k] = dict(alpha=a, t0_s=t0, T_fit=T, logT_fit=float(np.log10(T)), T_trans1=P["trans_1"], logT_trans1=float(np.log10(P["trans_1"])),
                  rms=float(np.sqrt(np.mean(r.fun ** 2))), n_fit=int(len(tf)), logT_range_2xSSE=[float(np.log10(rc2 / 10 ** ok.max())), float(np.log10(rc2 / 10 ** ok.min()))],
                  H_after_1s=float(s[t >= 1][0]), dp0_kPa=float(d[0, 1]))
    tc = np.logspace(np.log10(0.1), np.log10(t[-1]), 200); sc = cbp(tc / t0, a)
    m1 = t >= 1.0; td, sd = deriv(t[m1], s[m1]); tdc, sdc = deriv(tc, sc)
    ax.plot(t, s, "o", ms=2.6, mfc="white", mec=CD, mew=0.6, zorder=3)
    ax.plot(td[sd > 0], sd[sd > 0], "+", ms=3.6, mew=0.7, c=CV, zorder=3)
    ax.plot(tc, sc, c=CM, lw=1.1, zorder=4); ax.plot(tdc[sdc > 0], sdc[sdc > 0], c=CM, lw=1.0, ls="--", zorder=4)
    ax.axvspan(0.08, 1.0, color=GREY, alpha=0.18, lw=0, zorder=0)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set(xlim=(0.08, 1e3), ylim=(3e-3, 1.5), xlabel="time since shut-in (s)")
    ax.set_title(f"pt_inj1p1_{k}   Δp₀ = {d[0, 1]:.0f} kPa", fontsize=6.5, color=INK, pad=3)
    ax.text(0.03, 0.03, f"this fit: log T = {np.log10(T):.2f}\n  (2×SSE: {res[k]['logT_range_2xSSE'][0]:.1f} to {res[k]['logT_range_2xSSE'][1]:.1f})\nhytool: log T = {np.log10(P['trans_1']):.2f}\nα = {a:.1e}, rms {res[k]['rms']:.3f}", transform=ax.transAxes,
            fontsize=5.6, color=INK, ha="left", va="bottom", linespacing=1.3)
axs[0].set_ylabel("$H/H_0$,  −d$H$/dln$t$")
for ax, l in zip(axs, "abc"): ST.letter(ax, l, dx_mm=-12, dy_mm=3)
from matplotlib.lines import Line2D as L
h = [L([], [], ls="", marker="o", ms=3, mfc="white", mec=CD, mew=0.6, label="data $H/H_0$"), L([], [], ls="", marker="+", ms=4, c=CV, label="data −d$H$/dln$t$"),
     L([], [], c=CM, lw=1.1, label="pulse model (CBP/Neuzil)"), L([], [], c=CM, lw=1.0, ls="--", label="model derivative"),
     matplotlib.patches.Patch(color=GREY, alpha=0.3, label="before first 1 Hz sample")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=5, fontsize=5.8, handlelength=1.8, columnspacing=1.2)
JOUT.write_text(json.dumps(res, indent=1), encoding="utf-8"); print(json.dumps(res, indent=1))
ST.save(fig, str(STEM))
