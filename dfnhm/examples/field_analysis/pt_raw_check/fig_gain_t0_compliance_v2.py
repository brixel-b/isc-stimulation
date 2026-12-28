"""fig_gain_t0_compliance_v2 (28 Dec 2026, DESCRIPTIVE; v1 labels S1.1, S1.3, S3.1 crossed lines, legend gap): gain vs log T0 for the six stimulated intervals in both compliance
treatments (out/dk_samemethod_v1.csv): a. measured compliance (gain = mean log T_post - mean log T_pre, per-test compliance);
b. equal compliance (gain = mean log t0_pre - mean log t0_post; compliance assumed unchanged and cancels).
x = pre-stimulation log T0 with measured pre compliance (out/gains_prepost_v1.csv, "all"), the same in both panels.
Lines: OLS and the one-parameter constant-increment law fitted by weighted least squares.
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/fig_gain_t0_compliance_v2.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from scipy import stats
from scipy.optimize import minimize_scalar
import isc_style as ST
STEM = FIG / "fig_gain_t0_compliance_v2"; JOUT = OUT / "gain_t0_compliance_v2.json"; assert not STEM.with_suffix(".png").exists() and not JOUT.exists()
G = pd.read_csv(OUT / "gains_prepost_v1.csv"); G = G[G.selection == "all"].set_index("interval")
D = pd.read_csv(OUT / "dk_samemethod_v1.csv", index_col=0).loc[G.index]
x, sx = G.logT0.values, G.se0.values
lab = {"inj1p1": "S1.2", "inj1p2": "S1.1", "inj1p3": "S3.2", "inj1p4": "S3.1", "inj1p5": "S1.0", "inj2p1": "S1.3"}
law = lambda lx0, lxs: 3 * np.log10(1 + 10 ** ((lxs - lx0) / 3)); C = 9810 / (12 * 1.2e-3)
ST.apply(); plt.rcParams.update({"mathtext.default": "it"}); INK, GREY = "#222222", "#9a9a9a"; S1C, S3C = "#e66101", "#2e8b3a"
fig = ST.figure(180, 70); axs = [ST.axes(fig, 15, 15, 70, 48), ST.axes(fig, 104, 15, 70, 48)]
res = {}
OFF = {"meas": {"inj1p1": (0.12, 0.45), "inj1p2": (-0.17, -0.28), "inj1p3": (0.12, -0.38), "inj1p4": (-0.15, -0.5), "inj1p5": (0.17, 0.43), "inj2p1": (0.12, 0.62)},
       "eq": {"inj1p1": (0.12, 0.62), "inj1p2": (-0.17, -0.35), "inj1p3": (0.12, -0.35), "inj1p4": (-0.15, 0.55), "inj1p5": (0.17, 0.38), "inj2p1": (0.12, -0.45)}}
for ax, v, title in zip(axs, ("meas", "eq"), ("measured compliance", "equal compliance")):
    g, sg = D[f"dlog_{v}"].values, D[f"se_{v}"].values
    r = stats.linregress(x, g); m = minimize_scalar(lambda q: np.sum(((g - law(x, q)) / sg) ** 2), bounds=(-12, -3), method="bounded")
    db = float(np.cbrt(10 ** m.x / C) * 1e6); res[v] = dict(ols_slope=r.slope, ols_se=r.stderr, R2=r.rvalue ** 2, p=r.pvalue, logTstar=float(m.x), db_um=db, chi2=float(m.fun), p_chi2=float(stats.chi2.sf(m.fun, 5)))
    xx = np.linspace(-10.8, -5.6, 200); ax.plot(xx, r.intercept + r.slope * xx, c=INK, lw=1.0, zorder=2); ax.plot(xx, law(xx, m.x), c=INK, lw=1.0, ls="--", zorder=2)
    ax.axhline(0, c=GREY, lw=0.6, zorder=0)
    for i, iv in enumerate(G.index):
        c, mk = (S1C, "o") if lab[iv].startswith("S1") else (S3C, "D")
        ax.errorbar(x[i], g[i], xerr=sx[i], yerr=sg[i], fmt=mk, ms=5, mfc=c, mec="black", mew=0.5, ecolor=c, elinewidth=0.8, capsize=0, zorder=5)
        dx, dy = OFF[v][iv]; ax.text(x[i] + dx, g[i] + dy, lab[iv], fontsize=5.9, color=INK, ha="right" if dx < 0 else "left", va="center", zorder=6)
    ax.set(xlim=(-10.8, -5.6), ylim=(-1.2, 4.0), xlabel="pre-stimulation log $T_0$ (m²/s)", ylabel="gain log($T_1/T_0$)")
    ax.set_title(title, fontsize=7, color=INK, loc="left", pad=4)
    ax.text(0.97, 0.96, f"OLS slope {r.slope:.2f} ± {r.stderr:.2f}  (R² {r.rvalue**2:.2f}, p {r.pvalue:.3f})\nconstant increment: Δb = {db:.0f} µm, χ² {m.fun:.1f}/5",
            transform=ax.transAxes, fontsize=5.8, color=INK, ha="right", va="top", linespacing=1.35)
for ax, s in zip(axs, "ab"): ST.letter(ax, s)
h = [L([], [], ls="", marker="o", ms=5, mfc=S1C, mec="black", mew=0.5, label="S1"), L([], [], ls="", marker="D", ms=4.6, mfc=S3C, mec="black", mew=0.5, label="S3"),
     L([], [], c=INK, lw=1.0, label="OLS"), L([], [], c=INK, lw=1.0, ls="--", label="constant increment")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=4, fontsize=5.8, handlelength=1.8, columnspacing=1.4)
JOUT.write_text(json.dumps(res, indent=1), encoding="utf-8"); print(json.dumps(res, indent=1))
ST.save(fig, str(STEM))
