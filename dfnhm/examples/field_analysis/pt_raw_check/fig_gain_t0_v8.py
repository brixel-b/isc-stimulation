"""fig_gain_t0_v8 (29 Dec 2026): transmissivity gain vs pre-stimulation T0 with the constant aperture-increase fit, as fig_gain_t0_v7 but with the
gains of record v2 as primary (Bernard 29 Dec 08:52: "v2, v3 as sensitivity"): Grimsel intervals from gains_prepost_v2 (rule selection,
measured compliance), INJ1-2 with the added post pulse test (gains_prepost_v3, descriptive) as an open ring with its own fit in the caption.
Law G = 3 log10(1 + (T*/T0)^(1/3)), weighted least squares; 95 % CI where chi2 <= min + 3.84 (scaled by chi2/dof when > 1);
db = (12 mu T*/rho g)^(1/3), mu = 1.2e-3 Pa s (Grimsel) and 1.0e-3 (Bedretto, Mont Terri). Bedretto intervals 8 and 14 (Broeker et al. 2024,
Table 2; +-0.2 log assumed on each T, so +-0.28 on G); Mont Terri FS-B: pre T 1e-12, BFS-B2 pulse tests 1.8, 24 and 349 days after
(Guglielmi et al. 2025). Error bars +-1 s.e. Replaces fig_additive_model_grimsel_v8 (original pulse-test gains) and fig_gain_t0_v7 (v3 primary).
usage (from the repository root): python3 -I -B dfnhm/examples/field_analysis/pt_raw_check/fig_gain_t0_v8.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG
import isc_style as ISC
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D; from matplotlib.patches import Patch
from scipy.optimize import minimize_scalar
STEM = FIG / "fig_gain_t0_v8"; assert not STEM.with_suffix(".png").exists()
RG = 9810.0; law = lambda x, lts: 3 * np.log10(1 + 10 ** ((lts - x) / 3)); db = lambda lts, mu: (12 * mu * 10 ** lts / RG) ** (1 / 3) * 1e6
def fitband(x, g, s):
    f = lambda v: np.sum(((g - law(x, v)) / s) ** 2); o = minimize_scalar(f, bounds=(-14, -3), method="bounded")
    gr = np.linspace(o.x - 3, o.x + 3, 6001); c2 = np.array([f(v) for v in gr]); sc = max(1.0, o.fun / (len(x) - 1)); ci = gr[c2 <= o.fun + 3.84 * sc]
    return o.x, ci.min(), ci.max(), o.fun
R = pd.read_csv(OUT / "gains_prepost_v3.csv"); R = R[(R.selection == "rule") & (R.compliance == "measured")]
V2 = R[R.test_set == "base"].set_index("interval"); V3 = R[R.test_set == "added"].set_index("interval")
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
NAME = {"inj1p1": "INJ1-1", "inj1p2": "INJ1-2", "inj1p3": "INJ1-3", "inj1p4": "INJ1-4", "inj1p5": "INJ1-5", "inj2p1": "INJ2-1"}
S1C, S3C, BC, MTC, GREY = "#e66101", "#2e8b3a", "#444444", "#7b3294", "#7f7f7f"; ZONE = {i: (S3C if i in ("inj1p3", "inj1p4") else S1C) for i in IV}
gx, gg, gs, gxe = (V2.loc[IV, c].values for c in ("logT_pre", "G", "seG", "se_pre"))
lG, lGlo, lGhi, c2G = fitband(gx, gg, gs); l3, l3lo, l3hi, _ = fitband(V3.loc[IV, "logT_pre"].values, V3.loc[IV, "G"].values, V3.loc[IV, "seG"].values)
bx = np.log10([2.3e-9, 3.3e-8]); bg = np.array([np.log10(5.6e-8 / 2.3e-9), np.log10(2.3e-7 / 3.3e-8)]); bs = np.full(2, np.hypot(0.2, 0.2))
lB, lBlo, lBhi, _ = fitband(bx, bg, bs)
MT = [(1.8, 5.8e-9), (24, 1.7e-9), (349, 4.1e-10)]; MTdb = [db(np.log10(1e-12 * (10 ** (np.log10(t / 1e-12) / 3) - 1) ** 3), 1e-3) for _, t in MT]
print(f"Grimsel v2: db {db(lG, 1.2e-3):.1f} um [{db(lGlo, 1.2e-3):.1f}, {db(lGhi, 1.2e-3):.1f}], chi2 {c2G:.2f}; v3: db {db(l3, 1.2e-3):.1f} [{db(l3lo, 1.2e-3):.1f}, {db(l3hi, 1.2e-3):.1f}]; "
      f"Bedretto db {db(lB, 1e-3):.1f} [{db(lBlo, 1e-3):.1f}, {db(lBhi, 1e-3):.1f}]; Mont Terri db {[round(v) for v in MTdb]}")
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": "#6b6b6b", "xtick.color": "#6b6b6b", "ytick.color": "#6b6b6b"})
xs = np.linspace(-12.3, -6, 300)
fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.45), sharey=True, layout="constrained")
def band(ax, l, lo, hi):
    ax.fill_between(xs, law(xs, lo), law(xs, hi), color="#d9d9d9", lw=0, zorder=0); ax.plot(xs, law(xs, l), color="#222222", lw=1.4, zorder=2)
def grimsel(ax, faint=False):
    for i, iv in enumerate(IV):
        ax.errorbar(gx[i], gg[i], xerr=gxe[i], yerr=gs[i], fmt="o", ms=4 if faint else 5.5, color=ZONE[iv], mec="white", mew=0.6, elinewidth=1.0, alpha=0.35 if faint else 1, zorder=3)
BOX = dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.85)
ax = axs[0]; band(ax, lG, lGlo, lGhi); grimsel(ax)
ax.plot(V3.loc["inj1p2", "logT_pre"], V3.loc["inj1p2", "G"], "o", ms=9, mfc="none", mec=GREY, mew=1.0, zorder=5)
OFF = {"inj1p1": (-34, -34), "inj1p2": (-40, -14), "inj1p3": (-36, -18), "inj1p4": (10, 10), "inj1p5": (-40, 8), "inj2p1": (10, 6)}
for i, iv in enumerate(IV): ax.annotate(NAME[iv], (gx[i], gg[i]), xytext=OFF[iv], textcoords="offset points", fontsize=7, bbox=BOX, arrowprops=dict(arrowstyle="-", color="#9a9a9a", lw=0.5, shrinkA=0, shrinkB=3))
ax.text(0.97, 0.97, f"Δb = {db(lG, 1.2e-3):.0f} µm\n95 % CI {db(lGlo, 1.2e-3):.0f}–{db(lGhi, 1.2e-3):.0f}", transform=ax.transAxes, ha="right", va="top", fontsize=8)
ax.set_title("Grimsel ISC (granite)", loc="left", fontsize=8.5)
ax = axs[1]; ax.plot(xs, law(xs, lG), color=GREY, lw=1.0, ls="--", zorder=1); band(ax, lB, lBlo, lBhi); grimsel(ax, faint=True)
ax.errorbar(bx, bg, yerr=bs, fmt="s", ms=6, color=BC, mec="white", mew=0.6, elinewidth=1.0, zorder=4)
ax.annotate("14", (bx[0], bg[0]), xytext=(-14, -12), textcoords="offset points", fontsize=8, bbox=BOX); ax.annotate("8", (bx[1], bg[1]), xytext=(5, 5), textcoords="offset points", fontsize=8)
ax.text(0.97, 0.97, f"Δb = {db(lB, 1e-3):.0f} µm\n95 % CI {db(lBlo, 1e-3):.0f}–{db(lBhi, 1e-3):.0f}", transform=ax.transAxes, ha="right", va="top", fontsize=8)
ax.set_title("BedrettoLab ST1 (granite)", loc="left", fontsize=8.5)
ax = axs[2]; ax.plot(xs, law(xs, lG), color=GREY, lw=1.0, ls="--"); ax.plot(xs, law(xs, lB), color=GREY, lw=1.0, ls=":"); grimsel(ax, faint=True)
for (dd, t), dbv in zip(MT, MTdb):
    G = np.log10(t / 1e-12); ax.plot(-12, G, "D", ms=6, color=MTC, mec="white", mew=0.6, zorder=4)
    ax.annotate(f"{dd:g} d ({dbv:.0f} µm)", (-12, G), xytext=(7, -3), textcoords="offset points", fontsize=7.5, zorder=5, bbox=BOX)
ax.set_title("Mont Terri FS-B (clay fault)", loc="left", fontsize=8.5)
for a, l in zip(axs, "abc"):
    a.axhline(0, color="#cccccc", lw=0.8, zorder=0); a.set_xlim(-12.5, -5.8); a.set_ylim(-1.8, 5.9); a.set_xticks([-12, -10, -8, -6])
    a.set_xlabel("log$_{10}$ T$_0$ (m²/s)"); a.text(-0.12, 1.04, l, transform=a.transAxes, fontsize=11, fontweight="bold", va="bottom")
    for sp in ("top", "right"): a.spines[sp].set_visible(False)
axs[0].set_ylabel("Gain log$_{10}$(T$_1$/T$_0$)")
H = [Line2D([], [], ls="", marker="o", ms=5, color=S1C, label="Grimsel S1"), Line2D([], [], ls="", marker="o", ms=5, color=S3C, label="Grimsel S3"),
     Line2D([], [], ls="", marker="o", ms=8, mfc="none", mec=GREY, label=f"INJ1-2 with added test (fit {db(l3, 1.2e-3):.0f} µm)"),
     Line2D([], [], ls="", marker="s", ms=5, color=BC, label="Bedretto int. 8, 14"), Line2D([], [], ls="", marker="D", ms=5, color=MTC, label="Mont Terri, days after"),
     Line2D([], [], color="#222222", lw=1.4, label="constant Δb fit"), Patch(color="#d9d9d9", label="95 % CI of fit"),
     Line2D([], [], color=GREY, ls="--", label="Grimsel fit"), Line2D([], [], color=GREY, ls=":", label="Bedretto fit")]
fig.legend(handles=H, loc="outside lower center", ncol=5, fontsize=6.4, frameon=False, handlelength=1.6, columnspacing=1.0)
prob = ISC.check(fig); print("layout problems:", prob)
if not prob: fig.savefig(str(STEM) + ".png", dpi=300, bbox_inches="tight"); print("saved", STEM)
