"""v3 (27 Dec): "Grimsel slip" label off the psi = 1 deg line; saturating curve label says it gives a near-constant db.
v2 (27 Dec): labels moved off lines (1:1, saturating, psi = 1 deg), density panel rescaled, legend in math text, tighter layout.
v1: Behaviour of the additive aperture model compared with other aperture-based models of stimulation-induced change (27 Dec 2026).
THEORY ONLY, no field data (the Grimsel T0 values of S1.2 / S1.3 are being checked, running log 27 Dec 01:50-01:56).
All curves for a single fracture, cubic law T = C b^3, C = rho g / (12 mu), mu = 1.2e-3 Pa s. Every model is anchored at the same point,
log T0 = -8 -> gain G = log(T1/T0) = 1.5 (b0 = 24.5 um, i.e. added aperture 53 um), so only the shape differs.
Models:
  multiplicative     b1 = f b0 (constant factor). Equivalent to Willis-Richards et al. (1996) when the initial aperture a0 and the slip U
                     both scale with patch size R (a0 = beta R, U = d tau R / (gamma G)), see the additive-model doc section 4.
  additive (paper)   b1 = b0 + db, db independent of b0. Equivalent to Willis-Richards with slip and dilation angle independent of a0.
  power family       db = A b0^p, here p = 0.5 (between the two).
  ceiling            T1 = T_max for every interval (log T_max = -6.5), no loss allowed.
a: G vs log T0;  b: log T1 vs log T0 (convergence);  c: added aperture vs slip, Willis-Richards linear dilation db = U tan(psi)
(hydraulic psi 1 and 4 deg, mechanical 10 deg) and a saturating form db = db_max (1 - exp(-U/U_c)); shaded: Grimsel slip range 0.2-1.6 mm
(Krietsch 2020, thesis Table 6.1);  d: distribution of log T1 when log T0 ~ N(-8, 1), with its standard deviation.
usage (from the repository root): python3 dfnhm/examples/field_analysis/windows/fig_model_behaviour_v3.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import FIG
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
import isc_style as ST

STEM = FIG / "fig_model_behaviour_v3"; assert not STEM.with_suffix(".png").exists()
INK, TK, GREY = "#222222", "#555555", "#a8a8a8"
C = 1000 * 9.81 / (12 * 1.2e-3)
b_of = lambda lt: np.cbrt(10.0**lt / C) * 1e6          # um
lt_of = lambda b: np.log10(C * (b * 1e-6)**3)
LT_A, G_A = -8.0, 1.5; B_A = b_of(LT_A); DB = B_A * (10**(G_A / 3) - 1); LTMAX = -6.5
MOD = {  # name: (function log T0 -> log T1, colour, line style, width)
    "additive (this study)": (lambda lt: lt_of(b_of(lt) + DB), INK, "-", 1.4),
    "multiplicative (Willis-Richards, $a_0$ and $U$ ∝ $R$)": (lambda lt: lt + G_A, ST.QUAL[0], "--", 1.0),
    "power family, Δb ∝ $b_0^{0.5}$": (lambda lt: lt_of(b_of(lt) + DB * np.sqrt(b_of(lt) / B_A)), ST.QUAL[2], "-.", 1.0),
    "common ceiling, $T_1 = T_{max}$": (lambda lt: np.maximum(lt, LTMAX), ST.QUAL[3], ":", 1.3),
}
ST.apply(); plt.rcParams.update({"mathtext.default": "it"})
fig = ST.figure(150, 120)
axa, axb = ST.axes(fig, 16, 74, 52, 40), ST.axes(fig, 90, 74, 52, 40)
axc, axd = ST.axes(fig, 16, 20, 52, 40), ST.axes(fig, 90, 20, 52, 40)
x = np.linspace(-11, -5, 400)

# a: gain vs T0
for k, (f, c, ls, lw) in MOD.items(): axa.plot(x, f(x) - x, c=c, ls=ls, lw=lw)
axa.plot(LT_A, G_A, "o", ms=4, mfc="white", mec=INK, mew=0.8, zorder=5)
axa.annotate("common anchor", (LT_A, G_A), xytext=(8, 14), textcoords="offset points", fontsize=6, color=TK,
             arrowprops=dict(arrowstyle="-", color=TK, lw=0.5))
axa.axhline(0, c=GREY, lw=0.6, zorder=0)
axa.set(xlim=(-11, -5), ylim=(-0.2, 4.6), xlabel="log $T_0$ (m²/s)", ylabel="gain log($T_1/T_0$)")

# b: T1 vs T0
axb.plot(x, x, c=GREY, lw=0.7, zorder=0); axb.text(-9.6, -10.25, "1:1", fontsize=6, color=GREY, ha="left", va="center")
for k, (f, c, ls, lw) in MOD.items(): axb.plot(x, f(x), c=c, ls=ls, lw=lw)
axb.set(xlim=(-11, -5), ylim=(-11, -4), xlabel="log $T_0$ (m²/s)", ylabel="log $T_1$ (m²/s)")
axb.text(-10.8, -4.5, "additive: slope = $b_0/b_1$ → 0 as $b_0$ → 0", fontsize=6, color=TK, va="center")

# c: added aperture vs slip
U = np.linspace(0, 3, 300)
axc.axvspan(0.2, 1.6, color="#eeeeee", lw=0, zorder=0); axc.text(1.15, 1.5, "Grimsel slip", fontsize=6, color=TK, ha="center", va="bottom")
for psi, ls in ((10, "--"), (4, "-"), (1, ":")):
    axc.plot(U, U * 1e3 * np.tan(np.radians(psi)), c=ST.QUAL[0], ls=ls, lw=1.0)
    ul, dy = {10: (0.55, -3), 4: (1.45, -3), 1: (2.3, -7)}[psi]
    axc.text(ul + 0.06, ul * 1e3 * np.tan(np.radians(psi)) + dy, f"ψ = {psi}°", fontsize=6, color=ST.QUAL[0], ha="left", va="top")
axc.plot(U, 60 * (1 - np.exp(-U / 0.5)), c=INK, lw=1.4)
axc.text(2.95, 63, "saturating → near-constant Δb", fontsize=6, color=INK, ha="right", va="bottom")
axc.set(xlim=(0, 3), ylim=(0, 125), xlabel="slip $U$ (mm)", ylabel="added aperture Δb (µm)")
axc.text(2.95, 120, "Willis-Richards:\nΔb = U tan ψ", fontsize=6, color=ST.QUAL[0], va="top", ha="right")

# d: distributions
xs = np.linspace(-13, -3, 4001); p0 = np.exp(-0.5 * (xs - LT_A)**2) / np.sqrt(2 * np.pi)
axd.fill_between(xs, p0, color="#dddddd", lw=0, zorder=0)
sd = lambda y: np.sqrt(np.trapezoid(p0 * (y - np.trapezoid(p0 * y, xs))**2, xs))
lab = [f"log $T_0$: σ = 1.00"]
for k, (f, c, ls, lw) in list(MOD.items())[:3]:
    y = f(xs); dens = p0 / np.gradient(y, xs); axd.plot(y, dens, c=c, ls=ls, lw=lw)
axd.set(xlim=(-11, -4), ylim=(0, 1.6), xlabel="log $T$ (m²/s)", ylabel="probability density")
sds = [sd(MOD[k][0](xs)) for k in list(MOD)[:3]]
axd.text(-10.85, 1.53, f"σ(log $T$)\n$T_0$  1.00\nadditive  {sds[0]:.2f}\nmultipl.  {sds[1]:.2f}\npower  {sds[2]:.2f}", fontsize=6, color=TK, va="top", linespacing=1.35)
axd.text(-8.0, 0.2, "$T_0$", fontsize=6.5, color="#888888", ha="center")

for ax, s in zip((axa, axb, axc, axd), "abcd"): ST.letter(ax, s)
h = [L([], [], c=c, ls=ls, lw=lw, label=k) for k, (f, c, ls, lw) in MOD.items()]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=2, fontsize=6.2, handlelength=2.6, columnspacing=1.8)
ST.save(fig, str(STEM))
