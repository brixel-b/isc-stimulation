"""fig_gain_aperture_mon v6 (27 Dec 2026): S1.2 and S3.1 labels in b placed above / below their error bars.
v5 (27 Dec 2026): labels moved off curves, fit line and error bars (S3.1 in a with a leader line).
v4 (27 Dec 2026): Bernard's original pulse-test fits as the primary values for the six stimulated intervals
(decision 27 Dec 02:33: the row shift of posths_pt_summary.txt starts after these intervals; the refit adds the equal-compliance assumption
and 5/6 poor post fits), refit shown as robustness. DESCRIPTIVE, not pre-registered. Monitoring packer intervals only (2-12.5 m),
Jan vs Mar 2017; no Krietsch (2020) values, no Bedretto.
a: log(T1/T0) vs log T0, original fits (filled, +-1 s.e. of the gain) with OLS line; refit gain (hollow grey).
b: added aperture db = b1 - b0 vs b0, b = (12 mu T / rho g)^(1/3), mu = 1.2e-3 Pa s (+-1 s.e. propagated from s.e. of log T0 and log T1);
   constant-db weighted mean (dashed) with chi2 test; refit (hollow grey); constant-gain rays x10 (dash-dot), x100 (dotted).
Inputs (all frozen): out/additive_model_v1.json (log T0, gains, db, sdb, statistics), isc_in/src/data/pre_post_interval_k.csv (s.e.),
isc_in/src/data/hs_injection.csv (zone names). Caveats: INJ1.P1 (S1.2, 7 m) and INJ2.P1 (S1.3, 12.5 m) hold more than the stimulated zone;
S1.2 post value from one test. usage (from the repository root): python3 dfnhm/examples/field_analysis/windows/fig_gain_aperture_mon_v6.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
import isc_style as ST

STEM = FIG / "fig_gain_aperture_mon_v6"; assert not STEM.with_suffix(".png").exists()
INK, TK, GREY = "#222222", "#555555", "#a8a8a8"; S1C, S3C = "#e66101", "#2e8b3a"
C = 1000 * 9.81 / (12 * 1.2e-3); bum = lambda lt: np.cbrt(10.0**np.asarray(lt) / C) * 1e6
Z = dict(pd.read_csv(FIELD_DATA / "hs_injection.csv", encoding="utf-8")[["interval", "shear_zone"]].values)
K = pd.read_csv(FIELD_DATA / "pre_post_interval_k.csv", index_col=0, encoding="utf-8")
G = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]; O = G["original"]
IV = G["intervals"]; LT = np.array(G["logT0"]); GO = np.array(G["G_original"]); GR = np.array(G["G_refit"])
SG = K.loc[IV, "se_d"].values; DB, SDB = np.array(O["db_um"]), np.array(O["sdb_um"]); B0 = bum(LT); DBR = bum(LT + GR) - B0
OFF = {"S1.0": (6, -3), "S1.1": (-6, -8), "S1.2": (6, 8), "S1.3": (6, 4), "S3.1": (-10, -20), "S3.2": (6, -7)}
OFFb = {"S1.0": (-5, 5), "S1.1": (6, -4), "S1.2": (0, 20), "S1.3": (6, 4), "S3.1": (0, -22), "S3.2": (7, -8)}
ha = lambda o: "right" if o[0] < 0 else ("center" if o[0] == 0 else "left")

ST.apply(); plt.rcParams.update({"mathtext.default": "it"})
fig = ST.figure(160, 80); axa, axb = ST.axes(fig, 15, 22, 58, 52), ST.axes(fig, 95, 22, 58, 52)

xs = np.linspace(-9.8, -5.8, 300)
for db, ls in ((10, ":"), (30, "--"), (60, "-")):
    y = 3 * np.log10(1 + db / bum(xs)); m = y <= 2.9
    axa.plot(xs[m], y[m], c=GREY, lw=0.7, ls=ls, zorder=1)
    axa.text(-5.75, 3 * np.log10(1 + db / bum(-5.8)), f"{db} µm", fontsize=6, color=TK, va="center", ha="left")
axa.axhline(0, c=GREY, lw=0.6, zorder=0)
sl, ic = np.polyfit(LT, GO, 1); xf = np.array([-9.6, -6.2]); axa.plot(xf, ic + sl * xf, c=INK, lw=1.0, zorder=2)
axa.text(-6.0, 2.62, f"original fits: slope {O['slope_G_vs_logT0']:.2f} ± {O['slope_se']:.2f}\n$R^2$ = {O['R2']:.2f}, p = {O['slope_p']:.4f}",
         fontsize=6, color=INK, ha="right", va="top", linespacing=1.3)
bb = np.logspace(np.log10(2), 2, 200)
for f, ls in ((10, "-."), (100, ":")):
    s_ = f**(1 / 3) - 1; m = s_ * bb <= 78; axb.plot(bb[m], s_ * bb[m], c=GREY, lw=0.8, ls=ls, zorder=1)
axb.axhline(0, c=GREY, lw=0.6, zorder=0)
axb.axhline(O["db_weighted_mean_um"], c=INK, lw=1.0, ls="--", zorder=2)
axb.text(2.3, O["db_weighted_mean_um"] + 3, f"constant Δb = {O['db_weighted_mean_um']:.0f} µm\nχ² = {O['chi2_const_db']:.1f}/{O['dof']}, p = {O['p_const_db']:.2f}",
         fontsize=6, color=INK, ha="left", va="bottom", linespacing=1.3)
for i, iv in enumerate(IV):
    z = Z[iv]; c = S1C if z.startswith("S1") else S3C; mk = "o" if z.startswith("S1") else "D"
    axa.plot(LT[i], GR[i], ls="", marker=mk, ms=4.4, mfc="white", mec=GREY, mew=0.9, zorder=3)
    axa.errorbar(LT[i], GO[i], yerr=SG[i], fmt=mk, ms=5.0, mfc=c, mec="black", mew=0.5, ecolor=c, elinewidth=0.8, capsize=0, zorder=4)
    axa.annotate(z, (LT[i], GO[i]), xytext=OFF[z], textcoords="offset points", fontsize=6, color=INK, ha=ha(OFF[z]), va="center",
                 arrowprops=dict(arrowstyle="-", color=TK, lw=0.4, shrinkA=1, shrinkB=3) if z == "S3.1" else None)
    axb.plot(B0[i], DBR[i], ls="", marker=mk, ms=4.4, mfc="white", mec=GREY, mew=0.9, zorder=3)
    axb.errorbar(B0[i], DB[i], yerr=SDB[i], fmt=mk, ms=5.0, mfc=c, mec="black", mew=0.5, ecolor=c, elinewidth=0.8, capsize=0, zorder=4)
    axb.annotate(z, (B0[i], DB[i]), xytext=OFFb[z], textcoords="offset points", fontsize=6, color=INK, ha=ha(OFFb[z]), va="center")
axa.set(xlim=(-9.8, -5.8), ylim=(-0.25, 2.9), xlabel="initial log $T_0$ (m²/s)", ylabel="gain log($T_1/T_0$)"); axa.set_xticks([-9, -8, -7, -6])
axb.set_xscale("log"); axb.set(xlim=(2, 100), ylim=(-8, 90), xlabel="initial hydraulic aperture $b_0$ (µm)", ylabel="added aperture Δ$b$ (µm)")
for ax, s in zip((axa, axb), "ab"): ST.letter(ax, s)
h = [L([], [], ls="", marker="o", ms=5, mfc=S1C, mec="black", mew=0.5, label="S1, original fit (±1 s.e.)"),
     L([], [], ls="", marker="D", ms=5, mfc=S3C, mec="black", mew=0.5, label="S3, original fit (±1 s.e.)"),
     L([], [], ls="", marker="o", ms=4.4, mfc="white", mec=GREY, mew=0.9, label="equal-compliance refit"),
     L([], [], c=GREY, lw=0.7, ls="--", label="a: constant added aperture"),
     L([], [], c=GREY, lw=0.8, ls="-.", label="b: constant gain ×10 in $T$"),
     L([], [], c=GREY, lw=0.8, ls=":", label="b: constant gain ×100 in $T$")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=5.9, handlelength=2.0, columnspacing=1.4)
ST.save(fig, str(STEM))
