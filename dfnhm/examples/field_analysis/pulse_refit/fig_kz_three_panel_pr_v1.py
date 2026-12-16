"""Three-panel ceiling figure (kz_three_panel.py, Bernard's reference) rebuilt with the equal-compliance pulse-test refit (v1, 16 Dec 2026).
DESCRIPTIVE, post hoc. log k0 = original pre fits (isc_in data/pre_post_interval_k.csv); log k1 = log k0 + dlogT_refit from out/pr/intervals.csv
(tag pr-results-20261216: compliance equal pre/post per interval, free alpha). Error bars: s.e. of the refit = half-range of the per-test log tau
divided by sqrt(n), combined pre/post (0 where a campaign has a single test). Intervals not injected: 9 of 10 with a refit (PRP2-1 pre record empty).
usage (from dfnhm/examples): python3 field_analysis/pulse_refit/fig_kz_three_panel_pr_v1.py <out stem>"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); import isc_style as SS
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
INK, INK2 = "#222222", "#6b6b6b"                          # same axis styling as cri_style_fig.py (diffusivity figure)
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "legend.edgecolor": "0.8"})
Z = 0.48
ISC = "/home/claude/isc_in/src/data"; EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = sys.argv[1]
K = pd.read_csv(f"{ISC}/pre_post_interval_k.csv", index_col=0); H = pd.read_csv(f"{ISC}/hs_injection.csv").set_index("interval")
PR = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0)
sd = lambda rg, n: np.where(n > 1, (rg / 2) / np.sqrt(n.clip(lower=1)), 0.0)
K["dlogk"] = PR.dlogT_refit.reindex(K.index); K["logk1"] = K.logk0 + K.dlogk
K["se1"] = sd(PR.post_logtau_rng.reindex(K.index), PR.n_post.reindex(K.index).fillna(0))
K["se_d"] = np.sqrt(K.se1 ** 2 + sd(PR.pre_logtau_rng.reindex(K.index), PR.n_pre.reindex(K.index).fillna(0)) ** 2)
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
DB = pd.read_csv(f"{ISC}/achtziger2017_kz.csv")                 # Achtziger-Zupancic et al. (2017) database: interval mid-depth (m), used log k
A.scatter(DB.logk, DB.z_m/1000, s=12.0, c="#d9d9d9", lw=0, alpha=0.6, zorder=0, rasterized=True, label=f"crystalline-rock data (n = {len(DB):,})")
A.plot(MI(z), z, c="C1", lw=1.3, ls="--", label="mean crust\n(Manning & Ingebritsen 1999)")
A.plot(AZ(z), z, c="k", lw=0.9, alpha=0.6, label="crystalline rock\n(Achtziger-Zupančič et al. 2017)")
A.axhline(Z, c="0.6", lw=0.6, ls=":", zorder=0)
for j, (k_, row) in enumerate(S.sort_values("logk0").iterrows()):
    c, mk = STY[row.zone]; A.scatter(row.logk0, Z, marker=mk, s=42, c=c, edgecolor="k", lw=0.5, zorder=4)
    lx, lz = {"s1.0": (-18.1, 0.34), "s1.1": (-16.6, 0.34), "s1.3": (-16.8, 0.63), "s3.2": (-14.9, 0.34), "s1.2": (-14.4, 0.63), "s3.1": (-13.2, 0.34)}[row.zone]
    A.annotate(row.zone, (row.logk0, Z), xytext=(lx, lz), textcoords="data", ha="center", va="center", fontsize=6, color="0.15",
               bbox=dict(fc="w", ec="none", pad=0.4, alpha=0.85), arrowprops=dict(arrowstyle="-", color="0.4", lw=0.5, shrinkA=0, shrinkB=4), zorder=5)
A.set_xlim(-20, -10); A.set_ylim(2.0, 0.0); A.xaxis.set_ticks_position("top"); A.xaxis.set_label_position("top")
A.set_xlabel("log k (m$^2$)"); A.set_ylabel("depth (km)")
h1, l1 = A.get_legend_handles_labels()
LA = A.legend(h1, l1, fontsize=5.6, loc="lower left", frameon=True, framealpha=0.9, edgecolor="0.8", handlelength=2.2, labelspacing=0.5)
LA.legend_handles[0].set_sizes([10]); LA.legend_handles[0].set_alpha(1)
A.text(-0.25, 1.06, "a", transform=A.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")
# b. log(k/k0) vs log k0
B = ax[1]; xs = np.linspace(-17.6, -13.4, 100)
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
    B.annotate(row.zone, (row.logk0, row.dlogk), xytext={"s1.3": (-20, -2), "s1.1": (6, -6), "s1.2": (7, -2), "s3.1": (4, 6), "s3.2": (5, 4)}.get(row.zone, (4, 4)), textcoords="offset points", fontsize=6, color="0.25")
B.axhline(0, c="0.4", lw=0.6)
B.text(0.96, 0.95, f"$k/k_0 = 10^{{{r.intercept:.1f}}}\\,k_0^{{{r.slope:.2f}}}$\nR² = {r.rvalue**2:.2f}", transform=B.transAxes, ha="right", va="top", fontsize=7, color="#1f5fc9")
B.set_xlim(-17.6, -13.4); B.set_ylim(-0.5, 3.2); B.set_xlabel("pre-stimulation log $k_0$ (m$^2$)"); B.set_ylabel("log($k/k_0$)")
B.legend(fontsize=5.8, loc="lower left", frameon=False)
B.text(-0.2, 1.0, "b", transform=B.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")
# c. log k1 vs log k0
C = ax[2]; x = np.linspace(-18.3, -11.5, 50)
C.plot(x, x, c="0.5", lw=0.8); C.text(-17.25, -17.65, "1:1", fontsize=6.5, color="0.4", rotation=52)
C.axhline(MI(Z), c="C1", lw=0.6, ls="--"); C.text(-18.2, MI(Z) + 0.07, f"mean crust at {Z} km ({MI(Z):.1f})", fontsize=6, va="bottom", color="C1", bbox=dict(fc="w", ec="none", pad=0.6))
C.scatter(O.logk0, O.logk1, s=9, c="#c8c8c8", lw=0, zorder=2)
xx = np.linspace(x0.min() - 0.3, kstar, 30); C.fill_between(xx, xx, xx + r.slope*xx + r.intercept, color="#deebfa", lw=0, zorder=0)
pass  # label moved to the legend (no room between the points and the 1:1 line)
C.plot(xx, xx + r.slope*xx + r.intercept, c="k", lw=1.1)
C.scatter([kstar], [kstar], marker="*", s=70, c="k", ec="k", lw=0.5, zorder=6)
hc = [plt.Line2D([], [], c="k", lw=1.1), plt.Line2D([], [], marker="*", ls="", ms=9, c="k"), plt.Rectangle((0, 0), 1, 1, fc="#deebfa", ec="none")]

for k_, row in S.iterrows():
    c, mk = STY[row.zone]
    C.errorbar(row.logk0, row.logk1, xerr=row.se0, yerr=row.se1, fmt=mk, ms=5, c=c, mec="k", mew=0.5, ecolor=c, elinewidth=0.8, zorder=5)
    C.annotate(row.zone, (row.logk0, row.logk1), xytext={"s1.0": (-4, 9), "s1.3": (6, 13), "s1.1": (15, -3), "s1.2": (-14, 3), "s3.1": (12, -8)}.get(row.zone, (6, -9)), textcoords="offset points", ha="center", fontsize=6, color="0.25")
C.set_xlim(-18.3, -11.5); C.set_ylim(-18.3, -11.5)
C.set_xlabel("pre-stimulation log $k_0$ (m$^2$)"); C.set_ylabel("post-stimulation log $k_1$ (m$^2$)")
C.text(-0.22, 1.0, "c", transform=C.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")
for a_ in (B, C):
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
hf = [plt.Line2D([], [], marker=m, ls="", ms=5.5, mfc=FC, mec="k", mew=0.5) for m in ("o", "D")]
hg = [plt.Line2D([], [], marker="o", ls="", ms=3.5, mfc="#c8c8c8", mec="none")]
fig.legend(hf + hg + hc, ["stimulated S1 fault patches", "stimulated S3 fault patches", f"intervals not injected (c, n = {len(O)})", f"fit (c): log k$_1$ = {1 + r.slope:.2f} log k$_0$ {r.intercept:+.2f}", f"zero-gain point (c), straight-line extrapolation: log k* = {kstar:.1f}", "convergence of residual permeability (c)"],
           loc="outside lower center", ncol=3, fontsize=7, frameon=False, handletextpad=0.4, columnspacing=2.0)
fig.text(0.995, 0.995, "equal-compliance pulse-test refit; log $k_0$ from original pre fits", fontsize=5.6, color=INK2, ha="right", va="top")
SS.save(fig, OUT)
print(round(r.intercept, 2), round(r.slope, 3), round(kstar, 2))
