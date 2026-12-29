"""fig_kz_three_panel_samemethod_v6 (29 Dec 2026, DESCRIPTIVE): v5 on the gains of record v2 (out/gains_prepost_v2.csv, rule selection, measured
compliance: storage from V/dp, exclusion rules of gains_prepost_v2_rules.md) instead of v1 ("all"); y range of b extended to show the error bars;
open marker in b: INJ1-2 (S1.1) with the added post pulse test (gains_prepost_v3, descriptive sensitivity). Fits and nulls as v5.
fig_kz_three_panel_samemethod_v5 (28 Dec 2026, DESCRIPTIVE; v2-v4 moved labels off error bars and lines; v5: convergence note below the error bars, c s3.1 label off the mean-crust line): the three-panel permeability figure (isc_in/src/scripts/kz_three_panel.py,
same format and code) redrawn with the six stimulated intervals from the same-method pre/post pulse-test refits
(out/gains_prepost_v1.csv, selection "all"; Python CBP/Neuzil fits of both campaigns).
T -> k: each interval keeps the T->k offset of the paper table (logk0_table - logT0_JGR, i.e. the same interval length and fluid
properties as before), applied to both pre and post, so gains are those of the refit. Errors: se0, se1 and seG from the refit.
Intervals not injected (grey, panel c) are unchanged from pre_post_interval_k.csv (not refitted).
Panel c keeps the straight-line zero-gain extrapolation of the original figure.
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/fig_kz_three_panel_samemethod_v5.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import isc_style as ISC

import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
INK, INK2 = "#222222", "#6b6b6b"                          # same axis styling as cri_style_fig.py (diffusivity figure)
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "legend.edgecolor": "0.8"})
Z = 0.48
K = pd.read_csv(FIELD_DATA / "pre_post_interval_k.csv", index_col=0, encoding="utf-8"); H = pd.read_csv(FIELD_DATA / "hs_injection.csv", encoding="utf-8").set_index("interval")
STEM = FIG / "fig_kz_three_panel_samemethod_v6"; assert not STEM.with_suffix(".png").exists()
G = pd.read_csv(OUT / "gains_prepost_v2.csv"); G = G[(G.selection == "rule") & (G.compliance == "measured")].set_index("interval")
G = G.rename(columns=dict(logT_pre="logT0", logT_post="logT1", se_pre="se0", se_post="se1"))
G3 = pd.read_csv(OUT / "gains_prepost_v3.csv"); G3 = G3[(G3.test_set == "added") & (G3.selection == "rule") & (G3.compliance == "measured")].set_index("interval")
RAW = pd.read_csv(OUT / "pt_raw_check_v1.csv", index_col=0)          # logT0 = mean of JGR pre values per interval
OFF = K.loc[G.index, "logk0"] - RAW.loc[G.index, "logT0"]            # paper T->k offset per interval
K = K.copy(); K.loc[G.index, "logk0"] = G.logT0 + OFF; K.loc[G.index, "logk1"] = G.logT1 + OFF
K.loc[G.index, "dlogk"] = G.G; K.loc[G.index, "se0"] = G.se0; K.loc[G.index, "se1"] = G.se1; K.loc[G.index, "se_d"] = G.seG
ST = ["inj1p4", "inj1p1", "inj1p3", "inj2p1", "inj1p2", "inj1p5"]; S = K.loc[ST].copy(); S["zone"] = H.loc[ST, "shear_zone"].str.lower().values
O = K.drop(ST).dropna(subset=["logk0", "logk1"])
FC = "C0"                                               # one colour for all stimulated fault patches; symbol = fault family
STY = {z: (FC, "D" if z.startswith("s3") else "o") for z in ["s3.1", "s1.2", "s3.2", "s1.3", "s1.1", "s1.0"]}
MI = lambda z: -14 - 3.2*np.log10(z); IM = lambda z: -11.5 - 3.2*np.log10(z); AZ = lambda z: -16.3 - 1.5*np.log10(z)
x0, y = S.logk0.values, S.dlogk.values; r = stats.linregress(x0, y); kstar = -r.intercept/r.slope
rng = np.random.default_rng(1); bs = []
for _ in range(4000):
    i = rng.integers(0, 6, 6)
    if len(set(x0[i])) > 2: q = stats.linregress(x0[i], y[i]); bs.append(-q.intercept/q.slope)
klo, khi = np.percentile(bs, [2.5, 97.5])
fig, ax = plt.subplots(1, 3, figsize=(7.48, 3.8), layout="constrained", gridspec_kw={"width_ratios": [0.9, 1, 1]})
# a. k-z, linear depth
A = ax[0]; z = np.linspace(0.005, 2.0, 400)
DB = pd.read_csv(FIELD_DATA / "achtziger2017_kz.csv", encoding="utf-8")                 # Achtziger-Zupancic et al. (2017) database: interval mid-depth (m), used log k
A.scatter(DB.logk, DB.z_m/1000, s=12.0, c="#d9d9d9", lw=0, alpha=0.6, zorder=0, rasterized=True, label=f"crystalline-rock data (n = {len(DB):,})")
A.plot(MI(z), z, c="C1", lw=1.3, ls="--", label="mean crust\n(Manning & Ingebritsen 1999)")
A.plot(AZ(z), z, c="k", lw=0.9, alpha=0.6, label="crystalline rock\n(Achtziger-Zupančič et al. 2017)")
A.axhline(Z, c="0.6", lw=0.6, ls=":", zorder=0)
for j, (k_, row) in enumerate(S.sort_values("logk0").iterrows()):
    c, mk = STY[row.zone]; A.scatter(row.logk0, Z, marker=mk, s=42, c=c, edgecolor="k", lw=0.5, zorder=4)
    lx, lz = {"s1.0": (-16.9, 0.34), "s1.1": (-18.5, 0.34), "s1.3": (-16.3, 0.63), "s3.2": (-15.3, 0.34), "s1.2": (-14.7, 0.63), "s3.1": (-13.5, 0.34)}[row.zone]
    A.annotate(row.zone, (row.logk0, Z), xytext=(lx, lz), textcoords="data", ha="center", va="center", fontsize=6, color="0.15",
               bbox=dict(fc="w", ec="none", pad=0.4, alpha=0.85), arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5, shrinkA=0, shrinkB=4), zorder=5)
A.set_xlim(-20, -10); A.set_ylim(2.0, 0.0); A.xaxis.set_ticks_position("top"); A.xaxis.set_label_position("top")
A.set_xlabel("log k (m$^2$)"); A.set_ylabel("depth (km)")
h1, l1 = A.get_legend_handles_labels()
LA = A.legend(h1, l1, fontsize=5.6, loc="lower left", frameon=True, framealpha=0.9, edgecolor="0.8", handlelength=2.2, labelspacing=0.5)
LA.legend_handles[0].set_sizes([10]); LA.legend_handles[0].set_alpha(1)
A.text(-0.34, 1.0, "a", transform=A.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")
# b. log(k/k0) vs log k0
B = ax[1]; xs = np.linspace(-18.8, -13.4, 100)
# noise-only null: no dependence on k0, observed mean gain, measurement errors on both k0 and k1
null = []
for _ in range(4000):
    e0 = rng.normal(0, S.se0.values); e1 = rng.normal(0, S.se1.values)
    xo = x0 + e0; yo = (y.mean() + e1) - e0
    q = stats.linregress(xo, yo); null.append(q.intercept + q.slope*xs)
null = np.array(null); B.fill_between(xs, *np.percentile(null, [2.5, 97.5], 0), color="0.82", alpha=0.75, lw=0, zorder=1, label="noise-only null, 95% of fits")
n = len(x0); yh = r.intercept + r.slope*xs; sres = np.sqrt(np.sum((y - (r.intercept + r.slope*x0))**2)/(n - 2))
ci = stats.t.ppf(0.975, n - 2)*sres*np.sqrt(1/n + (xs - x0.mean())**2/np.sum((x0 - x0.mean())**2))
B.fill_between(xs, yh - ci, yh + ci, color="#deebfa", alpha=1.0, lw=0, zorder=0, label="power-law fit, 95% CI"); B.plot(xs, yh, c="#1f5fc9", lw=1.2)
for k_, row in S.iterrows():
    c, mk = STY[row.zone]
    B.errorbar(row.logk0, row.dlogk, xerr=row.se0, yerr=row.se_d, fmt=mk, ms=5, c=c, mec="k", mew=0.5, ecolor=c, elinewidth=0.8, zorder=4)
    B.annotate(row.zone, (row.logk0, row.dlogk), xytext={"s1.0": (-24, 8), "s1.1": (-26, -10), "s1.3": (10, 10), "s3.2": (-24, -12), "s3.1": (10, 8), "s1.2": (12, -10)}.get(row.zone, (4, 4)), textcoords="offset points", arrowprops=dict(arrowstyle="-", color="0.5", lw=0.4, shrinkA=0, shrinkB=3), fontsize=6, color="0.25")
B.axhline(0, c="0.4", lw=0.6)
B.text(0.96, 0.95, f"$k/k_0 = 10^{{{r.intercept:.1f}}}\\,k_0^{{{r.slope:.2f}}}$\nR² = {r.rvalue**2:.2f}", transform=B.transAxes, ha="right", va="top", fontsize=7, color="#1f5fc9")
B.set_xlim(-18.8, -13.4); B.set_ylim(-1.8, 4.3)
row3 = S.loc["inj1p2"]; B.scatter([row3.logk0], [G3.loc["inj1p2", "G"]], marker="o", s=30, facecolor="white", edgecolor=FC, lw=0.9, zorder=5, label="S1.1 with the added post test (v3)"); B.set_xlabel("pre-stimulation log $k_0$ (m$^2$)"); B.set_ylabel("log($k/k_0$)")
B.legend(fontsize=5.8, loc="lower left", frameon=False)
B.text(-0.2, 1.0, "b", transform=B.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")
# c. log k1 vs log k0
C = ax[2]; x = np.linspace(-18.3, -11.5, 50)
C.plot(x, x, c="0.5", lw=0.8); C.text(-17.25, -17.65, "1:1", fontsize=6.5, color="0.4", rotation=52)
C.axhline(MI(Z), c="C1", lw=0.6, ls="--"); C.text(-18.2, MI(Z) + 0.07, f"mean crust, {Z} km", fontsize=6, va="bottom", color="C1", bbox=dict(fc="w", ec="none", pad=0.6))
C.scatter(O.logk0, O.logk1, s=9, c="#c8c8c8", lw=0, zorder=2)
xx = np.linspace(x0.min() - 0.3, kstar, 30); C.fill_between(xx, xx, xx + r.slope*xx + r.intercept, color="#deebfa", lw=0, zorder=0)
C.text(-17.4, -16.5, "convergence\nof residual\npermeability", fontsize=5.8, color="#1f5fc9", ha="center", va="center", zorder=1)
C.plot(xx, xx + r.slope*xx + r.intercept, c="k", lw=1.1)
C.scatter([kstar], [kstar], marker="*", s=70, c="k", ec="k", lw=0.5, zorder=6)
hc = [plt.Line2D([], [], c="k", lw=1.1), plt.Line2D([], [], marker="*", ls="", ms=9, c="k")]

for k_, row in S.iterrows():
    c, mk = STY[row.zone]
    C.errorbar(row.logk0, row.logk1, xerr=row.se0, yerr=row.se1, fmt=mk, ms=5, c=c, mec="k", mew=0.5, ecolor=c, elinewidth=0.8, zorder=5)
    C.annotate(row.zone, (row.logk0, row.logk1), xytext={"s1.0": (-18, 6), "s1.1": (-16, -10), "s1.3": (12, -10), "s1.2": (14, -6), "s3.2": (-18, 6), "s3.1": (16, -10)}.get(row.zone, (6, -9)), textcoords="offset points", ha="center", arrowprops=dict(arrowstyle="-", color="0.5", lw=0.4, shrinkA=0, shrinkB=3), fontsize=6, color="0.25")
C.set_xlim(-18.3, -11.5); C.set_ylim(-18.3, -11.5)
C.set_xlabel("pre-stimulation log $k_0$ (m$^2$)"); C.set_ylabel("post-stimulation log $k_1$ (m$^2$)")
C.text(-0.22, 1.0, "c", transform=C.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")
for a_ in (B, C):
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
hf = [plt.Line2D([], [], marker=m, ls="", ms=5.5, mfc=FC, mec="k", mew=0.5) for m in ("o", "D")]
hg = [plt.Line2D([], [], marker="o", ls="", ms=3.5, mfc="#c8c8c8", mec="none")]
fig.legend(hf + hg + hc, ["stimulated S1 fault patches", "stimulated S3 fault patches", f"intervals not injected (c, n = {len(O)})", f"fit (c): log k$_1$ = {1 + r.slope:.2f} log k$_0$ {r.intercept:+.2f}", f"zero-gain point (c), straight-line extrapolation: log k* = {kstar:.1f}"],
           loc="outside lower center", ncol=3, fontsize=7, frameon=False, handletextpad=0.4, columnspacing=2.0)
prob = ISC.check(fig); print("layout problems:", prob)
if not prob: fig.savefig(str(STEM) + ".png", dpi=300, bbox_inches="tight"); print("saved", STEM)
print(round(r.intercept, 2), round(r.slope, 3), round(kstar, 2))
