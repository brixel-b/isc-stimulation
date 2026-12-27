"""fig_increment_collapse v3 (27 Dec 2026; v2 with panel c note moved top-left, clear of error bars): constant-increment (additive) law tested on three datasets with different mechanisms.
DESCRIPTIVE, not pre-registered. Law: G = log10(X1/X0) = 3 log10(1 + (X*/X0)^(1/3)), X = transmissivity or permeability, X* = the value
carried by the added aperture alone (cube law; fracture spacing and interval length cancel in the ratio). One parameter per dataset,
log X*, fitted by weighted least squares on G.
 Grimsel ISC (this study): six stimulated intervals, original pulse-test fits, X = T, weights 1/se_d^2 (out/additive_model_v1.json,
   isc_in/src/data/pre_post_interval_k.csv). Irreversible shear increment, ambient pressure before and after.
 BedrettoLab ST1: reactivated intervals 8 and 14 (Broker et al. 2024 gains, out/additive_model_v1.json), X = T, assumed sd 0.2 log.
 Yucca Mountain niches: Rutqvist (2015) Fig. 12, geometric-mean pre/post air-permeability ratio in six bins of initial k, three niches,
   X = k, weights 1/sd^2 (bin sd, not s.e.; n per bin unknown). Excavation-induced (stress-relief) opening, not stimulation.
   Digitized: data/rutqvist2015/fig12_digitized.csv.
a: Yucca Mountain bins vs log k0 with the fitted law; b: all three datasets collapsed, G vs log10(X0/X*), with the single curve
G = 3 log10(1 + 10^(-x/3)).
c: added aperture vs initial hydraulic aperture. Grimsel/Bedretto b from T = rho g b^3/(12 mu) (one fracture per interval;
   mu 1.2e-3 Grimsel, 1.0e-3 Bedretto). Yucca b from k = n b^3/(12 L), L = 0.3 m section, n = 1 (filled) or 3 (open) fractures
   per section (n unknown; both b0 and db scale as n^-1/3). Yucca error bars from bin sd (n = 1); last two bins exceed the axis.
   Horizontal lines: Grimsel inverse-variance mean db 53.0 +- 4.6 um (as main figure); band: Yucca fitted k* converted for n = 1-3.
usage (from the repository root): python3 dfnhm/examples/field_analysis/windows/fig_increment_collapse_v3.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
import isc_style as ST

STEM = FIG / "fig_increment_collapse_v3"; JOUT = OUT / "increment_collapse_v3.json"
assert not STEM.with_suffix(".png").exists() and not JOUT.exists()
INK, TK, GREY = "#222222", "#555555", "#a8a8a8"; S1C, S3C, BEDC, YMC = "#e66101", "#2e8b3a", "#0072B2", "#7b3294"
law = lambda lx0, lxs: 3 * np.log10(1 + 10 ** ((lxs - lx0) / 3))
def fit(lx0, g, s):
    f = lambda lxs: np.sum(((g - law(lx0, lxs)) / s) ** 2)
    r = minimize_scalar(f, bounds=(-20, 0), method="bounded"); c = r.fun
    lo = minimize_scalar(lambda t: (f(t) - c - 1) ** 2, bounds=(r.x - 3, r.x), method="bounded").x
    hi = minimize_scalar(lambda t: (f(t) - c - 1) ** 2, bounds=(r.x, r.x + 3), method="bounded").x
    return float(r.x), float(c), float(lo), float(hi)
M = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))
K = pd.read_csv(FIELD_DATA / "pre_post_interval_k.csv", index_col=0, encoding="utf-8")
Z = dict(pd.read_csv(FIELD_DATA / "hs_injection.csv", encoding="utf-8")[["interval", "shear_zone"]].values)
G = M["grimsel"]; gl = np.array(G["logT0"]); gg = np.array(G["G_original"]); gs = K.loc[G["intervals"], "se_d"].values
B = M["bedretto"]; bb = [(lt, g) for iv, lt, g in zip(B["intervals"], B["logT0"], B["G"]) if iv in (8, 14)]
bl = np.array([x[0] for x in bb]); bg = np.array([x[1] for x in bb]); bs = np.full(2, 0.2)
Y = pd.read_csv(ROOT / "data" / "rutqvist2015" / "fig12_digitized.csv", comment="#", encoding="utf-8")
yl, yg, ys = Y.log_k0_m2.values, Y.log_change_ratio.values, Y.sd.values
res = {}
for nm, (x, g, s) in {"grimsel": (gl, gg, gs), "bedretto": (bl, bg, bs), "yucca": (yl, yg, ys)}.items():
    xs, c, lo, hi = fit(x, g, s); res[nm] = dict(logXstar=xs, logXstar_1sigma=[lo, hi], chi2=c, dof=len(x) - 1,
        p=float(chi2.sf(c, len(x) - 1)), rms=float(np.sqrt(np.mean((g - law(x, xs)) ** 2))))
C = 1000 * 9.81 / (12 * 1.2e-3)
for nm in ("grimsel", "bedretto"): res[nm]["db_um_equiv"] = float(np.cbrt(10 ** res[nm]["logXstar"] / C) * 1e6)
res["notes"] = "Grimsel/Bedretto X = T (m2/s); Yucca X = k (m2); Yucca weights use bin sd, so its chi2 is not a test; Bedretto sd assumed."
JOUT.write_text(json.dumps(res, indent=1), encoding="utf-8"); print(json.dumps(res, indent=1))

ST.apply(); plt.rcParams.update({"mathtext.default": "it"})
fig = ST.figure(180, 80); axa, axb, axc = ST.axes(fig, 13, 24, 45, 50), ST.axes(fig, 72, 24, 45, 50), ST.axes(fig, 131, 24, 45, 50)
xx = np.linspace(-15, -9, 300); r = res["yucca"]
axa.plot(xx, law(xx, r["logXstar"]), c=INK, lw=1.2, zorder=3)
axa.errorbar(yl, yg, yerr=ys, fmt="o", ms=4.4, mfc=YMC, mec="black", mew=0.5, ecolor=YMC, elinewidth=0.8, capsize=0, zorder=5)
axa.axhline(0, c=GREY, lw=0.6, zorder=0)
axa.text(0.97, 0.96, f"log $k^*$ = {r['logXstar']:.1f}\nrms {r['rms']:.2f}", transform=axa.transAxes, fontsize=5.9, color=INK, ha="right", va="top", linespacing=1.3)
axa.set(xlim=(-15, -9), ylim=(-1.6, 3.0), xlabel="initial log $k_0$ (m²)", ylabel="gain log($k_1/k_0$)")
xc = np.linspace(-4, 4.5, 300); axb.plot(xc, law(0, -xc) if False else 3 * np.log10(1 + 10 ** (-xc / 3)), c=INK, lw=1.2, zorder=3)
axb.axhline(0, c=GREY, lw=0.6, zorder=0)
axb.errorbar(yl - r["logXstar"], yg, yerr=ys, fmt="o", ms=4.0, mfc=YMC, mec="black", mew=0.5, ecolor=YMC, elinewidth=0.6, capsize=0, alpha=0.9, zorder=4)
rg = res["grimsel"]
for i, iv in enumerate(G["intervals"]):
    c, mk = (S1C, "o") if Z[iv].startswith("S1") else (S3C, "D")
    axb.errorbar(gl[i] - rg["logXstar"], gg[i], yerr=gs[i], fmt=mk, ms=4.6, mfc=c, mec="black", mew=0.5, ecolor=c, elinewidth=0.8, capsize=0, zorder=6)
rb = res["bedretto"]; axb.plot(bl - rb["logXstar"], bg, ls="", marker="s", ms=4.4, mfc=BEDC, mec="black", mew=0.5, zorder=6)
axb.set(xlim=(-4, 4.5), ylim=(-1.6, 3.0), xlabel="log($X_0/X^*$)", ylabel="gain log($X_1/X_0$)")
axb.text(0.97, 0.96, "$G$ = 3 log(1 + $(X^*/X_0)^{1/3}$)", transform=axb.transAxes, fontsize=5.9, color=INK, ha="right", va="top")
L_Y = 0.3; rhog = 1000 * 9.81
gb0 = np.array(G["original"]["b0_um"]); gdb = np.array(G["original"]["db_um"]); gsdb = np.array(G["original"]["sdb_um"])
bb0 = np.cbrt(12 * 1.0e-3 * 10 ** bl / rhog) * 1e6; bdb = bb0 * (10 ** (bg / 3) - 1)
ylo, yhi = -60, 260
for n, filled in ((1, True), (3, False)):
    b0 = np.cbrt(12 * L_Y * 10 ** yl / n) * 1e6; db = b0 * (10 ** (yg / 3) - 1)
    if filled:
        lo = b0 * (10 ** ((yg - ys) / 3) - 1); hi = b0 * (10 ** ((yg + ys) / 3) - 1)
        axc.errorbar(b0, db, yerr=[db - lo, hi - db], fmt="none", ecolor=YMC, elinewidth=0.6, alpha=0.6, zorder=2)
        b01 = b0
    else:
        for x1, x3, d1, d3 in zip(b01, b0, db1, db): axc.plot([x1, x3], [d1, d3], c=YMC, lw=0.6, alpha=0.7, zorder=3)
    axc.plot(b0, db, ls="", marker="o", ms=4.0, mfc=YMC if filled else "white", mec=YMC if not filled else "black", mew=0.7 if not filled else 0.5, zorder=5)
    db1 = db
ky = 10 ** res["yucca"]["logXstar"]; dbn = [np.cbrt(12 * L_Y * ky / n) * 1e6 for n in (1, 3)]
res["yucca"]["db_um_n1_n3"] = [float(d) for d in dbn]
axc.axhspan(dbn[1], dbn[0], color=YMC, alpha=0.13, lw=0, zorder=0)
axc.axhline(53.0, c=INK, lw=0.9, ls="--", zorder=1)
axc.axhline(0, c=GREY, lw=0.6, zorder=0)
for i, iv in enumerate(G["intervals"]):
    c, mk = (S1C, "o") if Z[iv].startswith("S1") else (S3C, "D")
    axc.errorbar(gb0[i], gdb[i], yerr=gsdb[i], fmt=mk, ms=4.6, mfc=c, mec="black", mew=0.5, ecolor=c, elinewidth=0.8, capsize=0, zorder=6)
axc.plot(bb0, bdb, ls="", marker="s", ms=4.4, mfc=BEDC, mec="black", mew=0.5, zorder=6)
axc.set_xscale("log"); axc.set(xlim=(5, 2000), ylim=(ylo, yhi), xlabel="initial aperture $b_0$ (µm)", ylabel="added aperture Δ$b$ (µm)")
axc.text(0.04, 0.96, f"Grimsel mean 53 µm (dashed)\nYucca fit {dbn[1]:.0f}–{dbn[0]:.0f} µm (band)\nYucca: filled n = 1, open n = 3", transform=axc.transAxes, fontsize=5.6, color=INK, ha="left", va="top", linespacing=1.3)
JOUT.write_text(json.dumps(res, indent=1), encoding="utf-8")
for ax, s in zip((axa, axb, axc), "abc"): ST.letter(ax, s)
h = [L([], [], ls="", marker="o", ms=4.6, mfc=S1C, mec="black", mew=0.5, label="Grimsel S1 (shear stimulation)"),
     L([], [], ls="", marker="D", ms=4.6, mfc=S3C, mec="black", mew=0.5, label="Grimsel S3"),
     L([], [], ls="", marker="s", ms=4.4, mfc=BEDC, mec="black", mew=0.5, label="BedrettoLab ST1"),
     L([], [], ls="", marker="o", ms=4.4, mfc=YMC, mec="black", mew=0.5, label="Yucca Mountain niches (excavation; Rutqvist 2015)"),
     L([], [], c=INK, lw=1.2, label="constant-increment law")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=5.9, handlelength=2.0, columnspacing=1.4)
ST.save(fig, str(STEM))
