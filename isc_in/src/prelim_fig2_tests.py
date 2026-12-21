"""
Preliminary statistical checks on the Fig. 2 data of the ISC permeability manuscript.

!! Values below are DIGITISED FROM THE PDF FIGURES (Fig. 2b, 2c, Fig. 1B bar widths),
!! accurate to roughly +/-0.05 log units. Replace with the real table before any use
!! in the paper.

Tests
1. Errors-in-variables (orthogonal distance) fit of log k_post vs log k0, slope vs 1.
2. Regression-to-the-mean null model: if stimulation multiplied every patch by the
   same factor (true a = 0), how steep a slope does measurement error alone produce?
   Analytical expectation and Monte Carlo.
3. Robustness: leave-one-out slopes, s1-only slope, family-only model.
4. Decoupling of permeability gain and seismicity (Fig. 2c data), rank correlation.
"""
import numpy as np
import warnings; warnings.filterwarnings('ignore', category=DeprecationWarning)
from scipy import odr, stats

# ---- digitised data -------------------------------------------------------- #
#            fault   family  log k0   log(k/k0)  sd_y   sd_x   M_A
DATA = [("s1.0", "s1", -17.00, 2.30, 0.45, 0.25, -3.13),
        ("s1.3", "s1", -16.45, 1.95, 0.75, 0.25, -3.50),
        ("s1.1", "s1", -16.35, 1.76, 0.45, 0.25, -3.27),
        ("s3.2", "s3", -14.75, 0.92, 0.40, 0.35, -2.50),
        ("s1.2", "s1", -14.15, 1.20, 0.50, 0.25, -3.58),
        ("s3.1", "s3", -13.75, 0.77, 0.20, 0.15, -2.77)]
name = [d[0] for d in DATA]; fam = np.array([d[1] for d in DATA])
x = np.array([d[2] for d in DATA]); dk = np.array([d[3] for d in DATA])
sy = np.array([d[4] for d in DATA]); sx = np.array([d[5] for d in DATA])
MA = np.array([d[6] for d in DATA])
kp = x + dk                                   # log k_post
lines = []
P = lambda s: (print(s), lines.append(s))

# ---- 1. OLS and ODR -------------------------------------------------------- #
ols = stats.linregress(x, dk)
P(f"OLS  log(k/k0) on log k0: slope = {ols.slope:.3f} +/- {ols.stderr:.3f} "
  f"(manuscript a = 0.43 +/- 0.07), r = {ols.rvalue:.3f}, p = {ols.pvalue:.4f}")
# error on log k_post: sd(k/k0) already includes both measurements; use it as y-error
fit = odr.ODR(odr.RealData(x, kp, sx=sx, sy=sy), odr.unilinear, beta0=[0.6, -8]).run()
b, sb = fit.beta[0], fit.sd_beta[0]
t1 = (1 - b) / sb
P(f"ODR  log k_post on log k0: slope = {b:.3f} +/- {sb:.3f} -> implied a = {1-b:.3f}; "
  f"slope differs from 1 at t = {t1:.2f}, p = {2*stats.t.sf(abs(t1), len(x)-2):.4f}")

# ---- 2. regression-to-the-mean null ---------------------------------------- #
var_obs = np.var(x, ddof=1)
for se in (0.25, 0.5, 1.0):
    # spurious slope of (k_post - k0_obs) on k0_obs when k0_obs = k0_true + e:
    #   E[a_spur] = var(e) / var(k0_obs)
    P(f"null, measurement sd {se:.2f} log units on k0: expected spurious a = {se**2/var_obs:.3f}")
se_needed = np.sqrt(ols.slope * -1 * var_obs) if ols.slope < 0 else np.nan
P(f"measurement sd on k0 needed for error alone to give the observed slope: {se_needed:.2f} log units")

rng = np.random.default_rng(0)
n_mc, slopes = 20000, []
mean_gain = dk.mean()
for _ in range(n_mc):
    true_k0 = x + rng.normal(0, 0.0, 6)          # spread as observed
    e0 = rng.normal(0, sx)                         # error in k0 measurement
    ep = rng.normal(0, np.sqrt(np.maximum(sy**2 - sx**2, 0.05**2)))  # error in k_post
    k0_obs = true_k0 + e0
    kp_obs = true_k0 + mean_gain + ep             # null: same gain for every patch
    slopes.append(stats.linregress(k0_obs, kp_obs - k0_obs).slope)
slopes = np.array(slopes)
p_mc = np.mean(slopes <= ols.slope)
P(f"Monte Carlo null (uniform gain, digitised error bars): spurious slope "
  f"median {np.median(slopes):.3f}, 95% range [{np.percentile(slopes,2.5):.3f}, "
  f"{np.percentile(slopes,97.5):.3f}]; P(slope <= observed) = {p_mc:.4f}")

# ---- 3. robustness --------------------------------------------------------- #
loo = [stats.linregress(np.delete(x, i), np.delete(dk, i)).slope for i in range(6)]
P("leave-one-out slopes: " + ", ".join(f"{n}:{s:.2f}" for n, s in zip(name, loo)))
s1 = fam == "s1"
r1 = stats.linregress(x[s1], dk[s1])
P(f"s1 faults only (n=4): slope = {r1.slope:.3f} +/- {r1.stderr:.3f}, p = {r1.pvalue:.3f}")
# family-only model vs k0-only model (residual sum of squares, AICc)
def aicc(rss, n, k):
    return n * np.log(rss / n) + 2 * k + 2 * k * (k + 1) / (n - k - 1)
rss_k0 = np.sum((dk - (ols.intercept + ols.slope * x))**2)
rss_fam = sum(np.sum((dk[fam == f] - dk[fam == f].mean())**2) for f in ("s1", "s3"))
P(f"model comparison (n=6): k0-only RSS {rss_k0:.3f}, AICc {aicc(rss_k0,6,2):.2f} | "
  f"family-only RSS {rss_fam:.3f}, AICc {aicc(rss_fam,6,2):.2f}")

# ---- 4. decoupling with seismicity ----------------------------------------- #
rho, prho = stats.spearmanr(MA, dk)
P(f"log(k/k0) vs M_A, all six: Spearman rho = {rho:.2f}, p = {prho:.3f}")
P(f"family means: s1 log(k/k0) = {dk[s1].mean():.2f}, M_A = {MA[s1].mean():.2f} | "
  f"s3 log(k/k0) = {dk[~s1].mean():.2f}, M_A = {MA[~s1].mean():.2f}")
open("prelim_fig2_report.txt", "w").write("\n".join(lines) + "\n")

# ---- figure ---------------------------------------------------------------- #
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
TXT, TXT2, GRID = "#191919", "#666666", "#e5e5e5"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": TXT2, "axes.labelcolor": TXT,
                     "xtick.color": TXT2, "ytick.color": TXT2, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.axisbelow": True})
COL = {"s1.0": "#8c564b", "s1.3": "#d62728", "s1.1": "#9467bd",
       "s3.2": "#2ca02c", "s1.2": "#ff7f0e", "s3.1": "#1f77b4"}   # manuscript colours
MK = {"s1": "o", "s3": "D"}
fig, ax = plt.subplots(1, 3, figsize=(12, 3.8))

a = ax[0]
xx = np.linspace(-17.8, -13.2, 50)
a.plot(xx, xx, ls="--", color=TXT2, lw=1, label="1:1 (no change)")
a.plot(xx, xx + mean_gain, ls=":", color=TXT2, lw=1, label="uniform gain (null)")
a.plot(xx, fit.beta[0] * xx + fit.beta[1], color=TXT, lw=1.5,
       label=f"ODR slope {b:.2f} ± {sb:.2f}")
for i, n in enumerate(name):
    a.errorbar(x[i], kp[i], xerr=sx[i], yerr=sy[i], fmt=MK[fam[i]], color=COL[n],
               mec="k", mew=0.6, ms=7, elinewidth=1, capsize=0)
    off = {"s1.3": (-22, 8), "s1.1": (6, -10)}.get(n, (5, -10))
    a.annotate(n, (x[i], kp[i]), xytext=off, textcoords="offset points", fontsize=7,
               color=TXT2)
a.set_xlabel("log$_{10}$ k$_0$ [m$^2$]"); a.set_ylabel("log$_{10}$ k after stimulation [m$^2$]")
a.set_title("(a) Post- vs pre-stimulation permeability", loc="left", color=TXT)
a.legend(frameon=False, fontsize=7, loc="upper left")

a = ax[1]
a.hist(slopes, bins=60, color="#9cc3ef", edgecolor="white", linewidth=0.3)
a.axvline(ols.slope, color="#d62728", lw=2)
a.text(ols.slope, a.get_ylim()[1] * 0.92, f" observed\n slope {ols.slope:.2f}", color=TXT,
       fontsize=8, va="top")
a.set_xlabel("slope of log(k/k$_0$) on log k$_0$")
a.set_ylabel("Monte Carlo realisations")
a.set_title("(b) Slope from measurement error alone", loc="left", color=TXT)

a = ax[2]
for i, n in enumerate(name):
    a.errorbar(MA[i], dk[i], yerr=sy[i], fmt=MK[fam[i]], color=COL[n], mec="k", mew=0.6,
               ms=7, elinewidth=1, capsize=0)
    a.annotate(n, (MA[i], dk[i]), xytext=(6, 3), textcoords="offset points", fontsize=7,
               color=TXT2)
a.set_xlabel("mean maximum amplitude magnitude M$_A$")
a.set_ylabel("log$_{10}$(k/k$_0$) at injection interval")
a.set_title("(c) Seismicity vs permeability gain", loc="left", color=TXT)
a.text(0.98, 0.04, "circles: s1 faults   diamonds: s3 faults", transform=a.transAxes,
       ha="right", fontsize=7, color=TXT2)
fig.text(0.01, -0.02, "PRELIMINARY: values digitised from manuscript figures", fontsize=7,
         color="#d62728")
fig.tight_layout()
fig.savefig("prelim_fig2_tests.png", dpi=200, bbox_inches="tight", facecolor="white")
