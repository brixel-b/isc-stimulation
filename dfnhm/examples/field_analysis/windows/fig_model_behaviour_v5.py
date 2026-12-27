"""v5 (27 Dec): slip panel enlarged to full width at the bottom (now d) with its legend outside; distribution panel is now c;
Willis-Richards angles and data sources identified in the legend, D_max labels under the plateaus.
v4 (27 Dec): panel c replaced by a log-log added aperture vs slip panel with reservoir-model laws and data:
  Willis-Richards db = U tan(psi) (1, 4, 10 deg); McClure & Horne (2014) eq. 6 with slip capped at D_max (psi_e 2.5 deg, D_max 1 mm and 2 cm,
  their Tables 2-3; stress-free, i.e. without the 1/(1+9 sigma'/sigma_ref) factor); Kohl & Megel (2007) db = U tan(3 deg) with U = d_tau/K_s,
  K_s 1.37e9 Pa/m, d_tau 0.5-2 MPa (thick segment); Esaki et al. (1999) Table 2 hydraulic-aperture gain at 5 and 20 mm slip, sigma_n 1-20 MPa
  (e = sqrt(12 nu k_h / g), nu 1e-6); Grimsel stimulated intervals, original pulse-test fits (out/additive_model_v1.json, +-1 s.e.) vs slip
  ranges of Krietsch (2020) Table 6.1 (S3.2 slip unclear, omitted); BedrettoLab ST1 reactivated intervals 8 and 14 (db from Broker et al. 2024
  gains) placed at the SIMFIP slip range 0.19-0.59 mm of Broker et al. (2026), measured in other test intervals (dashed bar); Soultz rough
  section-level estimate (slip 2-19 mm, db 85-100 um, from Evans et al. 2005; additive-model doc). Panels a, b, d as v3.
v3 (27 Dec): "Grimsel slip" label off the psi = 1 deg line; saturating curve label says it gives a near-constant db.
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
usage (from the repository root): python3 dfnhm/examples/field_analysis/windows/fig_model_behaviour_v5.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import FIG
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
import isc_style as ST

STEM = FIG / "fig_model_behaviour_v5"; assert not STEM.with_suffix(".png").exists()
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
fig = ST.figure(150, 172)
axa, axb = ST.axes(fig, 16, 126, 52, 40), ST.axes(fig, 90, 126, 52, 40)
axc, axd = ST.axes(fig, 16, 13, 90, 48), ST.axes(fig, 16, 74, 52, 38)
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

# c: added aperture vs slip (log-log)
U = np.logspace(-1, np.log10(30), 300); MC = "#8e44ad"; KO = "#8c510a"
for psi, ls in ((10, "--"), (4, "-"), (1, ":")):
    axc.plot(U, U * 1e3 * np.tan(np.radians(psi)), c=ST.QUAL[0], ls=ls, lw=0.9, zorder=1)
for dmax, lab in ((1.0, "1 mm"), (20.0, "2 cm")):
    axc.plot(U, np.minimum(U, dmax) * 1e3 * np.tan(np.radians(2.5)), c=MC, lw=1.1, zorder=2)
    axc.text(28, dmax * 1e3 * np.tan(np.radians(2.5)) / 1.15, f"$D_{{max}}$ = {lab}", fontsize=6, color=MC, ha="right", va="top")
uk = np.array([0.5e6, 2e6]) / 1.37e9 * 1e3; axc.plot(uk, uk * 1e3 * np.tan(np.radians(3)), c=KO, lw=3.0, solid_capstyle="butt", zorder=3)
axc.add_patch(plt.Rectangle((2, 85), 17, 15, fc="#dddddd", ec="#999999", lw=0.5, zorder=0))
ES5, ES20 = [352, 328, 290, 144], [439, 330, 421, 267]
axc.plot([5] * 4, ES5, ls="", marker="^", ms=3.8, mfc="white", mec="#666666", mew=0.8, zorder=4)
axc.plot([20] * 4, ES20, ls="", marker="^", ms=3.8, mfc="white", mec="#666666", mew=0.8, zorder=4)
import json as _j
_o = _j.loads((ROOT / "dfnhm" / "examples" / "out" / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]["original"]
_db = dict(zip(["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"], zip(_o["db_um"], _o["sdb_um"])))
for iv, lo, hi, s3 in (("inj1p1", 0.9, 1.1, 0), ("inj1p2", 1.1, 1.4, 0), ("inj1p4", 0.6, 1.6, 1), ("inj1p5", 0.2, 0.8, 0), ("inj2p1", 0.7, 0.8, 0)):
    d, sd = _db[iv]; c = "#2e8b3a" if s3 else "#e66101"; mk = "D" if s3 else "o"; um = np.sqrt(lo * hi)
    axc.errorbar(um, d, xerr=[[um - lo], [hi - um]], yerr=sd, fmt=mk, ms=3.8, mfc=c, mec="black", mew=0.4, ecolor=c, elinewidth=0.7, capsize=0, zorder=5)
for d in (33.2, 28.5):
    axc.errorbar(np.sqrt(0.19 * 0.59), d, xerr=[[np.sqrt(0.19 * 0.59) - 0.19], [0.59 - np.sqrt(0.19 * 0.59)]], fmt="s", ms=3.6, mfc="#555555",
                 mec="black", mew=0.4, ecolor="#555555", elinewidth=0.7, capsize=0, ls="none", zorder=5)[2][0].set_linestyle("--")
axc.set_xscale("log"); axc.set_yscale("log")
axc.set(xlim=(0.1, 30), ylim=(2, 1500), xlabel="slip $U$ (mm)", ylabel="added aperture Δb (µm)")
hc = [L([], [], c=ST.QUAL[0], lw=0.9, ls="--", label="Willis-Richards, ψ = 10°"), L([], [], c=ST.QUAL[0], lw=0.9, label="Willis-Richards, ψ = 4°"),
      L([], [], c=ST.QUAL[0], lw=0.9, ls=":", label="Willis-Richards, ψ = 1°"), L([], [], c=MC, lw=1.1, label="McClure & Horne, capped"),
      L([], [], c=KO, lw=3.0, label="Kohl & Mégel"),
      L([], [], ls="", marker="o", ms=3.8, mfc="#e66101", mec="black", mew=0.4, label="Grimsel S1"),
      L([], [], ls="", marker="D", ms=3.8, mfc="#2e8b3a", mec="black", mew=0.4, label="Grimsel S3"),
      L([], [], ls="", marker="s", ms=3.6, mfc="#555555", mec="black", mew=0.4, label="BedrettoLab"),
      L([], [], ls="", marker="^", ms=3.8, mfc="white", mec="#666666", mew=0.8, label="Esaki et al., lab"),
      plt.Rectangle((0, 0), 1, 1, fc="#dddddd", ec="#999999", lw=0.5, label="Soultz (rough)")]
axc.legend(handles=hc, loc="center left", bbox_to_anchor=(1.03, 0.5), fontsize=5.8, handlelength=2.2, labelspacing=0.45)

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

for ax, s in zip((axa, axb, axd, axc), "abcd"): ST.letter(ax, s)
h = [L([], [], c=c, ls=ls, lw=lw, label=k) for k, (f, c, ls, lw) in MOD.items()]
fig.legend(handles=h, loc="center left", bbox_to_anchor=(80 / 150, 93 / 172), ncol=1, fontsize=6.2, handlelength=2.6, title="a–c", title_fontsize=6.2)
ST.save(fig, str(STEM))
