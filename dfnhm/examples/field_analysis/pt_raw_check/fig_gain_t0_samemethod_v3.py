"""fig_gain_t0_samemethod_v3 (28 Dec 2026, DESCRIPTIVE; v1 label S1.0 sat on the S1.1 error bar; v2 labels S1.0 and S1.1 were crossed by the fit lines): gain log(T1/T0) vs log T0 for the six stimulated intervals with pre and
post pulse tests fitted identically (out/gains_prepost_v1.csv, selection "all"); error bars = s.e. of log T0 and of the gain.
Grey open markers: values currently in the paper (out/additive_model_v1.json), joined to the new values by thin lines.
Lines: OLS fit and the one-parameter constant-increment law G = 3 log(1 + (T*/T0)^(1/3)) fitted by weighted least squares.
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/fig_gain_t0_samemethod_v3.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy import stats
from scipy.optimize import minimize_scalar
import isc_style as ST
STEM = FIG / "fig_gain_t0_samemethod_v3"; JOUT = OUT / "gain_t0_samemethod_v3.json"; assert not STEM.with_suffix(".png").exists() and not JOUT.exists()
R = pd.read_csv(OUT / "gains_prepost_v1.csv"); R = R[R.selection == "all"].set_index("interval")
Z = dict(pd.read_csv(FIELD_DATA / "hs_injection.csv", encoding="utf-8")[["interval", "shear_zone"]].values)
x, g, sx, sg = R.logT0.values, R.G.values, R.se0.values, R.seG.values
r = stats.linregress(x, g)
law = lambda lx0, lxs: 3 * np.log10(1 + 10 ** ((lxs - lx0) / 3))
f = lambda lxs: np.sum(((g - law(x, lxs)) / sg) ** 2); m = minimize_scalar(f, bounds=(-12, -3), method="bounded")
C = 9810 / (12 * 1.2e-3); db = float(np.cbrt(10 ** m.x / C) * 1e6); chi = float(m.fun)
res = dict(ols_slope=r.slope, ols_se=r.stderr, R2=r.rvalue ** 2, p=r.pvalue, logTstar=float(m.x), db_um=db, chi2=chi, dof=5, p_chi2=float(stats.chi2.sf(chi, 5)))
JOUT.write_text(json.dumps(res, indent=1), encoding="utf-8"); print(json.dumps(res, indent=1))
ST.apply(); plt.rcParams.update({"mathtext.default": "it"}); INK, GREY = "#222222", "#9a9a9a"; S1C, S3C = "#e66101", "#2e8b3a"
fig = ST.figure(100, 74); ax = ST.axes(fig, 15, 19, 78, 52)
xx = np.linspace(-10.8, -5.6, 200)
ax.plot(xx, r.intercept + r.slope * xx, c=INK, lw=1.0, zorder=2)
ax.plot(xx, law(xx, m.x), c=INK, lw=1.0, ls="--", zorder=2)
M = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]; U = dict(zip(M["intervals"], zip(M["logT0"], M["G_original"])))
for iv in R.index:
    ux, ug = U[iv]; ax.plot([ux, R.loc[iv, "logT0"]], [ug, R.loc[iv, "G"]], c=GREY, lw=0.5, zorder=1)
    ax.plot(ux, ug, "o" if Z[iv].startswith("S1") else "D", ms=4.0, mfc="white", mec=GREY, mew=0.7, zorder=3)
for iv in R.index:
    c, mk = (S1C, "o") if Z[iv].startswith("S1") else (S3C, "D")
    ax.errorbar(R.loc[iv, "logT0"], R.loc[iv, "G"], xerr=R.loc[iv, "se0"], yerr=R.loc[iv, "seG"], fmt=mk, ms=5, mfc=c, mec="black", mew=0.5,
                ecolor=c, elinewidth=0.8, capsize=0, zorder=5)
lab = {"inj1p1": "S1.2", "inj1p2": "S1.1", "inj1p3": "S3.2", "inj1p4": "S3.1", "inj1p5": "S1.0", "inj2p1": "S1.3"}
off = {"inj1p1": (0.12, 0.45), "inj1p2": (-0.17, -0.28), "inj1p3": (0.12, -0.38), "inj1p4": (0.12, -0.45), "inj1p5": (0.17, 0.43), "inj2p1": (0.12, 0.62)}
for iv in R.index:
    ax.text(R.loc[iv, "logT0"] + off[iv][0], R.loc[iv, "G"] + off[iv][1], lab[iv], fontsize=5.9, color=INK, ha="right" if off[iv][0] < 0 else "left", va="center")
ax.axhline(0, c=GREY, lw=0.6, zorder=0)
ax.set(xlim=(-10.8, -5.6), ylim=(-0.5, 4.0), xlabel="pre-stimulation log $T_0$ (m²/s)", ylabel="gain log($T_1/T_0$)")
ax.text(0.97, 0.96, f"OLS slope {r.slope:.2f} ± {r.stderr:.2f}  (R² {r.rvalue**2:.2f}, p {r.pvalue:.3f})\nconstant increment: Δb = {db:.0f} µm, χ² {chi:.1f}/5",
        transform=ax.transAxes, fontsize=5.8, color=INK, ha="right", va="top", linespacing=1.35)
h = [L([], [], ls="", marker="o", ms=5, mfc=S1C, mec="black", mew=0.5, label="S1, same-method refit"), L([], [], ls="", marker="D", ms=4.6, mfc=S3C, mec="black", mew=0.5, label="S3, same-method refit"),
     L([], [], ls="", marker="o", ms=4, mfc="white", mec=GREY, mew=0.7, label="values now in paper"), L([], [], c=INK, lw=1.0, label="OLS"), L([], [], c=INK, lw=1.0, ls="--", label="constant increment")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=5.6, handlelength=1.8, columnspacing=1.0)
ST.save(fig, str(STEM))
