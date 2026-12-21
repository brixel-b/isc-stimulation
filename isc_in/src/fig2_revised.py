"""Revised Figure 2: residual permeability changes from pre (Jan 2017) and post (Mar 2017) pulse tests.

(a) log k_post vs log k0, with a 1:1 line and crustal reference values at 0.5 km depth
(b) log(k/k0) vs log k0 for the stimulated intervals: ODR fit, bootstrap CI and a
    regression-to-the-mean null band
(c) log(k/k0) vs distance from the injection location, for every interval
"""
import os, numpy as np, pandas as pd, warnings
import matplotlib.pyplot as plt
from scipy import odr, stats
warnings.filterwarnings("ignore")

C_STIM, C_MON, INK, INK2 = "#257de0", "#f47230", "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})

DATA = os.environ.get("FIG2_DATA", "workbook")       # workbook | refitSfree | refitS6
t = pd.read_csv("data/pre_post_interval_k.csv" if DATA == "workbook" else f"data/interval_k_{DATA}.csv", index_col=0)
# Single-test intervals report only the curve-fit error: replace it with the median repeat-based SE
rep_se = np.median(pd.concat([t.loc[t.n0 > 1, "se0"], t.loc[t.n1 > 1, "se1"]]))
t.loc[t.n0 == 1, "se0"] = rep_se
t.loc[t.n1 == 1, "se1"] = rep_se
t["se_d"] = np.hypot(t.se0, t.se1)
stim, mon = t[t.dist == 0], t[t.dist > 0]

# Fault labels from Brixel thesis Table 3.4 (inj1p1 and inj2p1 both cross S1.2/S1.3: inj1p1 -> S1.2 stimulation, inj2p1 -> S1.3)
fault = {"inj1p5": "s1.0", "inj1p2": "s1.1", "inj2p1": "s1.3",
         "inj1p3": "s3.2", "inj1p1": "s1.2", "inj1p4": "s3.1"}

# ---- statistics for panel b -------------------------------------------------
x, y, sx = stim.logk0.values, stim.dlogk.values, stim.se0.values
sy = stim.se_d.values
lin = lambda B, x: B[0] + B[1] * x
o = odr.ODR(odr.RealData(x, y, sx=np.maximum(sx, 1e-3), sy=sy), odr.Model(lin), beta0=[0, -0.5]).run()
a0, a1 = o.beta
rng = np.random.default_rng(1)
boot, boot_lines = [], []
for _ in range(5000):
    i = rng.integers(0, len(x), len(x))
    if len(np.unique(x[i])) < 3: continue
    r = stats.linregress(x[i], y[i]); boot.append(r.slope); boot_lines.append((r.intercept, r.slope))
ci = np.percentile(boot, [2.5, 97.5])
# Regression-to-the-mean null: a uniform true change plus measurement noise only
null, null_lines = [], []
true0 = x.copy()
for _ in range(20000):
    k0m = true0 + rng.normal(0, sx)
    k1m = true0 + y.mean() + rng.normal(0, stim.se1.values)
    r = stats.linregress(k0m, k1m - k0m); null.append(r.slope); null_lines.append((r.intercept, r.slope))
null = np.array(null)
p_null = np.mean(null <= a1)
loo = [stats.linregress(np.delete(x, j), np.delete(y, j)).slope for j in range(len(x))]

# ---- figure -----------------------------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(7.48, 3.2), constrained_layout=True)
for a in ax:
    a.grid(True, lw=0.4, color="#e6e6e6"); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)

# (a)
import os
OPT = os.environ.get("FIG2_OPT", "A")  # A = convergence (chosen), B = crustal context
A = ax[0]
if OPT == "A":
    # Option A: convergence. Arrows from the 1:1 line (no change) to the measured post value
    lims = (-18.3, -11.8)
    A.plot(lims, lims, color=INK2, lw=0.8, ls="--", zorder=1)
    A.text(-17.55, -17.05, "1:1", color=INK2, fontsize=6.5, ha="right", va="center")
    A.axhline(-12.8, color="#b0b0b0", lw=0.6, ls=":", zorder=0)
    A.text(-18.2, -12.72, "crustal upper 10%, 0.5 km", fontsize=6, color=INK2, va="bottom")
    o2 = odr.ODR(odr.RealData(stim.logk0, stim.logk1, sx=np.maximum(stim.se0, 1e-3), sy=stim.se1),
                 odr.Model(lin), beta0=[0, 0.5]).run()
    xf = np.linspace(-17.6, -13.5, 20)
    A.plot(xf, o2.beta[0] + o2.beta[1] * xf, color=C_STIM, lw=1.2, zorder=2)
    for k, r in stim.iterrows():
        A.annotate("", xy=(r.logk0, r.logk1), xytext=(r.logk0, r.logk0),
                   arrowprops=dict(arrowstyle="-|>", color=C_STIM, lw=0.9, alpha=0.55, shrinkA=0, shrinkB=3,
                                   mutation_scale=7), zorder=2)
    A.errorbar(mon.logk0, mon.logk1, xerr=mon.se0, yerr=mon.se1, fmt="s", ms=4.5, mfc="white",
               mec=C_MON, ecolor=C_MON, elinewidth=0.8, capsize=0, mew=1.2, label="near field (10–20 m)", zorder=3)
    A.errorbar(stim.logk0, stim.logk1, xerr=stim.se0, yerr=stim.se1, fmt="o", ms=5, mfc=C_STIM,
               mec="white", ecolor=C_STIM, elinewidth=0.8, capsize=0, mew=0.8, label="stimulated (injection)", zorder=4)
    A.text(-18.0, -13.2, f"stimulated: slope {o2.beta[1]:.2f}\nrange {np.ptp(stim.logk0):.1f} → {np.ptp(stim.logk1):.1f}", fontsize=6.5, color=C_STIM, va="top", ha="left")
    A.set(xlim=lims, ylim=lims,
          xlabel=r"pre-stimulation log $k_0$ (m$^2$)", ylabel=r"post-stimulation log $k$ (m$^2$)")
    A.legend(loc="lower right", fontsize=6.5, frameon=True, fancybox=False, edgecolor=INK2, framealpha=1,
             handletextpad=0.3, borderpad=0.5)
else:
    # Option B: crustal context. Achtziger-Zupancic et al. (2017): log k = -1.5 log z(km) - 16.3
    zz = np.logspace(np.log10(0.05), np.log10(2.0), 100)
    A.plot(-1.5 * np.log10(zz) - 16.3, zz, color=INK2, lw=1.0, zorder=1)
    A.text(-1.5 * np.log10(0.09) - 16.3 + 0.15, 0.09, "global mean,\ncrystalline rock\n(Achtziger-Zupančič\net al., 2017)",
           fontsize=5.5, color=INK2, va="center")
    zisc = 0.48
    A.plot([-18.4, -12.8], [zisc, zisc], color="#b0b0b0", lw=5, solid_capstyle="butt", zorder=0, alpha=0.6)
    A.text(-12.75, zisc, "10–90%\nat 0.5 km", fontsize=5.5, color=INK2, va="center", ha="left")
    dz = np.geomspace(0.70, 1.45, len(stim))          # rows offset in depth for legibility only
    order = stim.sort_values("logk0").index
    for f_, k in zip(dz, order):
        r = stim.loc[k]; z = zisc * f_
        A.annotate("", xy=(r.logk1, z), xytext=(r.logk0, z),
                   arrowprops=dict(arrowstyle="-|>", color=C_STIM, lw=1.0, shrinkA=0, shrinkB=0, mutation_scale=7))
        A.plot(r.logk0, z, "o", ms=4, mfc="white", mec=C_STIM, mew=1)
        A.text(r.logk0 - 0.15, z, fault[k], fontsize=5.5, color=INK, va="center", ha="right")
    A.plot([], [], "o", ms=4, mfc="white", mec=C_STIM, label=r"$k_0$ → $k$, stimulated")
    A.set_yscale("log"); A.invert_yaxis()
    A.set(xlim=(-19, -11.3), ylim=(2.0, 0.05), xlabel=r"log $k$ (m$^2$)", ylabel="depth (km)")
    A.set_yticks([0.05, 0.1, 0.2, 0.5, 1, 2]); A.set_yticklabels(["0.05", "0.1", "0.2", "0.5", "1", "2"])
    A.legend(loc="lower right", bbox_to_anchor=(0.98, 0.08), fontsize=6.5, frameon=True, fancybox=False,
             edgecolor=INK2, framealpha=1, handletextpad=0.3, borderpad=0.5)
    A.text(0.03, 0.97, "ISC rows offset in\ndepth for legibility\n(all at ≈ 0.48 km)", transform=A.transAxes,
           fontsize=5.5, color=INK2, ha="left", va="top")

# (b)
B = ax[1]
xx = np.linspace(-17.6, -13.5, 50)
NL = np.array(null_lines); yn = NL[:, :1] + NL[:, 1:] * xx
B.fill_between(xx, *np.percentile(yn, [2.5, 97.5], axis=0), color="#d9d9d9", lw=0,
               label="noise-only null, 95% of fits")
BL = np.array(boot_lines); yf = BL[:, :1] + BL[:, 1:] * xx
B.fill_between(xx, *np.percentile(yf, [2.5, 97.5], axis=0), color=C_STIM, alpha=0.15, lw=0,
               label="power-law fit, 95% CI")
B.plot(xx, a0 + a1 * xx, color=C_STIM, lw=1.2)
B.axhline(0, color=INK2, lw=0.6)
B.errorbar(x, y, xerr=sx, yerr=sy, fmt="o", ms=5, mfc=C_STIM, mec="white", ecolor=C_STIM,
           elinewidth=0.8, capsize=0, mew=0.8, zorder=4)
off = {"inj1p2": (5, 3, "left"), "inj2p1": (-5, -9, "right"), "inj1p5": (5, 3, "left"),
       "inj1p3": (5, 2, "left"), "inj1p1": (-5, -9, "right"), "inj1p4": (5, 3, "left")}
for k, r in stim.iterrows():
    dx, dy, ha = off[k]
    B.annotate(f"{fault[k]}", (r.logk0, r.dlogk), xytext=(dx, dy), textcoords="offset points",
               fontsize=6.5, color=INK, ha=ha)
B.text(-14.6, 1.85, f"$k/k_0 = 10^{{{a0:.1f}}}\\,k_0^{{{a1:.2f}}}$", ha="center", va="bottom", fontsize=7.5,
       color=C_STIM)
B.set(xlim=(-17.6, -13.5), ylim=(-1.6, 3.6), xlabel=r"pre-stimulation log $k_0$ (m$^2$)",
      ylabel=r"log($k/k_0$)")
B.legend(loc="upper right", fontsize=6, frameon=False, borderaxespad=0.3)

# (c)
Cx = ax[2]
Cx.axhline(0, color=INK2, lw=0.6)
Cx.axhspan(-2 * rep_se * np.sqrt(2), 2 * rep_se * np.sqrt(2), color="#ececec", lw=0, zorder=0)
jit = np.linspace(-0.6, 0.6, len(stim))
Cx.errorbar(stim.dist + jit, stim.dlogk, yerr=stim.se_d, fmt="o", ms=5, mfc=C_STIM, mec="white",
            ecolor=C_STIM, elinewidth=0.8, capsize=0, mew=0.8, zorder=4)
Cx.errorbar(mon.dist, mon.dlogk, yerr=mon.se_d, fmt="s", ms=4.5, mfc="white", mec=C_MON,
            ecolor=C_MON, elinewidth=0.8, capsize=0, mew=1.2, zorder=3)
for k in [k for k in ["prp2p2", "prp2p1", "prp3p2", "inj2p5", "prp1p2"] if k in mon.index]:
    r = mon.loc[k]
    Cx.annotate(k, (r.dist, r.dlogk), xytext=(5, -2), textcoords="offset points", fontsize=6, color=INK2)
pm = stats.ttest_1samp(mon.dlogk, 0).pvalue
Cx.text(0.98, 0.98, f"mean, stimulated: +{stim.dlogk.mean():.1f}\nmean, near field: {mon.dlogk.mean():+.2f}"
        f"\n($p$ = {pm:.2f})", transform=Cx.transAxes, ha="right", va="top", fontsize=6.5, color=INK)
Cx.text(23.5, -0.42, "repeat-test noise (±2σ)", fontsize=5.5, color=INK2, ha="right", va="top")
Cx.set(xlim=(-2, 24), ylim=(-1.6, 3.6), xlabel="distance from injection location (m)",
       ylabel=r"log($k/k_0$)")

for a, l in zip(ax, "abc"):
    a.set_box_aspect(1.12)                      # identical square plotting areas -> aligned frames
    a.annotate(l + ".", xy=(0, 1), xycoords="axes fraction", xytext=(-34, 4), textcoords="offset points",
               fontweight="bold", fontsize=9, ha="left", va="bottom")
fig.align_xlabels(ax)
for a in (ax[1], ax[2]):
    a.set_yticks(np.arange(-1.5, 3.6, 0.5)); a.yaxis.set_major_formatter(plt.FormatStrFormatter("%.1f"))
tagout = "" if DATA == "workbook" else "_" + DATA
fig.savefig(f"fig2_option{OPT}{tagout}.png", dpi=300, bbox_inches="tight", pad_inches=0.03)
fig.savefig(f"fig2_option{OPT}{tagout}.pdf", bbox_inches="tight", pad_inches=0.03)

with open(f"fig2_stats_{DATA}.txt", "w") as f:
    f.write(f"replacement SE for single-test intervals (median repeat SE) = {rep_se:.3f}\n")
    f.write(f"ODR: log(k/k0) = {a0:.2f} + {a1:.3f} log k0  (se slope {o.sd_beta[1]:.3f})\n")
    f.write(f"bootstrap 95% CI slope: {ci}\nleave-one-out slopes: {np.round(loo, 2)}\n")
    f.write(f"RTM null slope: median {np.median(null):.3f}, sd {null.std():.3f}, p(null<=obs)={p_null:.5f}\n")
    f.write(f"monitoring mean {mon.dlogk.mean():.3f}, sd {mon.dlogk.std():.3f}, t-test p={pm:.3f}\n")
print(open(f"fig2_stats_{DATA}.txt").read())
