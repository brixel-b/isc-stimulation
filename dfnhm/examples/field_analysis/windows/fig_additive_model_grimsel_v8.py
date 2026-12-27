"""fig_additive_model_grimsel v8 (27 Dec 2026): S1.1 label in c also with a leader line (v7 label touched the S1.3 error bar).
v7 (27 Dec 2026): S1.1 label in b with a separate leader line, in c above-right of its marker.
v6 (27 Dec 2026): S1.1 labels in b and c moved off the Bedretto squares; legend in three columns.
v5 (27 Dec 2026): BedrettoLab ST1 reactivated intervals 8 and 14 added (Broker et al. 2024 gains,
out/additive_model_v1.json), blue squares, not used in the fit, no error bars (their 0.2 log uncertainty is assumed, not measured).
v4 (27 Dec 2026): S1.2 label in b placed between the model curve and the constant-gain line.
v3 (27 Dec 2026): S1.2 label in b moved above the model curve.
v2 (27 Dec 2026): labels moved off curves, lines and markers; gain rays in c end at 75 um.
v1 (27 Dec 2026): paper figure of the additive aperture model against the Grimsel stimulated intervals.
DESCRIPTIVE, not pre-registered. Data: Bernard's original pulse-test fits in the monitoring packer intervals (Jan vs Mar 2017), six stimulated
intervals; log T0, gains, b0, db, s.e. from out/additive_model_v1.json and isc_in/src/data/pre_post_interval_k.csv (frozen).
Model: b1 = b0 + db, T = rho g b^3 / (12 mu), mu = 1.2e-3 Pa s, G = 3 log10(1 + db/b0); db = inverse-variance weighted mean of the six
interval values (+-1 s.e. band). Alternative shown: constant gain (multiplicative), G = mean gain (unweighted: the S1.2 gain s.e. rests on one post test).
a: G vs log T0; b: log T1 vs log T0 with 1:1; c: db vs b0 (log axis) with constant-gain rays x10 and x100.
Caveats (caption): INJ1.P1 (S1.2, 7 m) and INJ2.P1 (S1.3, 12.5 m) include unstimulated fractures; S1.2 post value from one test.
usage (from the repository root): python3 dfnhm/examples/field_analysis/windows/fig_additive_model_grimsel_v8.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
from matplotlib.patches import Patch
import isc_style as ST

STEM = FIG / "fig_additive_model_grimsel_v8"; assert not STEM.with_suffix(".png").exists()
INK, TK, GREY = "#222222", "#555555", "#a8a8a8"; S1C, S3C = "#e66101", "#2e8b3a"; BAND = "#d9d9d9"
C = 1000 * 9.81 / (12 * 1.2e-3); bum = lambda lt: np.cbrt(10.0**np.asarray(lt) / C) * 1e6
gm = lambda lt, db: 3 * np.log10(1 + db / bum(lt))
Z = dict(pd.read_csv(FIELD_DATA / "hs_injection.csv", encoding="utf-8")[["interval", "shear_zone"]].values)
K = pd.read_csv(FIELD_DATA / "pre_post_interval_k.csv", index_col=0, encoding="utf-8")
G = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]; O = G["original"]
IV = G["intervals"]; LT = np.array(G["logT0"]); GO = np.array(G["G_original"]); SG = K.loc[IV, "se_d"].values
S0, S1 = K.loc[IV, "se0"].values, K.loc[IV, "se1"].values
DB, SDB = np.array(O["db_um"]), np.array(O["sdb_um"]); B0 = bum(LT)
w = 1 / SDB**2; DBM = float(np.sum(w * DB) / np.sum(w)); DBS = float(1 / np.sqrt(np.sum(w)))
GM = float(np.mean(GO))
rms_add = float(np.sqrt(np.mean((GO - gm(LT, DBM))**2))); rms_mul = float(np.sqrt(np.mean((GO - GM)**2)))
chi_add = float(np.sum(((DB - DBM) / SDB)**2))
print(f"db = {DBM:.1f} +- {DBS:.1f} um, chi2 {chi_add:.2f}/5, rms G additive {rms_add:.3f}, constant gain {GM:.2f} rms {rms_mul:.3f}")
zone = [Z[i] for i in IV]; isS1 = [z.startswith("S1") for z in zone]
BD = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["bedretto"]; BEDC = "#0072B2"
BED = [(f"B{iv}", lt, g) for iv, lt, g in zip(BD["intervals"], BD["logT0"], BD["G"]) if iv in (8, 14)]
def bed(ax, f, offs):
    for nm, lt, g in BED:
        x, y = f(lt, g); ax.plot(x, y, ls="", marker="s", ms=4.4, mfc=BEDC, mec="black", mew=0.5, zorder=5)
        o = offs[nm]; ax.annotate(nm, (x, y), xytext=o, textcoords="offset points", fontsize=5.8, color=INK, ha="right" if o[0] < 0 else ("center" if o[0] == 0 else "left"), va="center")

ST.apply(); plt.rcParams.update({"mathtext.default": "it"})
fig = ST.figure(180, 78)
axa, axb, axc = ST.axes(fig, 13, 26, 44, 44), ST.axes(fig, 72, 26, 44, 44), ST.axes(fig, 131, 26, 44, 44)
xs = np.linspace(-9.8, -5.8, 300)

def pts(ax, x, y, xe, ye, offs, lead=()):
    for i in range(len(IV)):
        c, mk = (S1C, "o") if isS1[i] else (S3C, "D")
        ax.errorbar(x[i], y[i], xerr=None if xe is None else xe[i], yerr=ye[i], fmt=mk, ms=4.6, mfc=c, mec="black", mew=0.5,
                    ecolor=c, elinewidth=0.8, capsize=0, zorder=5)
        o = offs[zone[i]]
        if zone[i] in lead:
            ax.annotate("", (x[i], y[i]), xytext=o, textcoords="offset points", arrowprops=dict(arrowstyle="-", color=TK, lw=0.4, shrinkA=0, shrinkB=3))
            o = (o[0] + (2 if o[0] >= 0 else -2), o[1])
        ax.annotate(zone[i], (x[i], y[i]), xytext=o, textcoords="offset points", fontsize=5.8, color=INK,
                    ha="right" if o[0] < 0 else ("center" if o[0] == 0 else "left"), va="center")

# a
axa.fill_between(xs, gm(xs, DBM - DBS), gm(xs, DBM + DBS), color=BAND, lw=0, zorder=1)
axa.plot(xs, gm(xs, DBM), c=INK, lw=1.2, zorder=3)
axa.axhline(GM, c=TK, lw=0.9, ls="--", zorder=2)
axa.axhline(0, c=GREY, lw=0.6, zorder=0)
pts(axa, LT, GO, None, SG, {"S1.0": (-6, 3), "S1.1": (-6, -4), "S1.2": (6, 6), "S1.3": (6, 5), "S3.1": (-6, -7), "S3.2": (-6, -6)})
bed(axa, lambda lt, g: (lt, g), {"B8": (0, -9), "B14": (-5, -7)})
axa.text(0.97, 0.96, f"additive: rms {rms_add:.2f}\nconstant gain: rms {rms_mul:.2f}", transform=axa.transAxes, fontsize=5.8, color=INK,
         ha="right", va="top", linespacing=1.3)
axa.set(xlim=(-9.8, -5.8), ylim=(0, 3.0), xlabel="initial log $T_0$ (m²/s)", ylabel="gain log($T_1/T_0$)"); axa.set_xticks([-9, -8, -7, -6])

# b
xb = np.linspace(-9.8, -5.8, 300)
axb.plot(xb, xb, c=GREY, lw=0.8, zorder=0); axb.text(-6.25, -6.55, "1:1", fontsize=5.8, color=TK, ha="left", va="top", rotation=0)
axb.fill_between(xb, xb + gm(xb, DBM - DBS), xb + gm(xb, DBM + DBS), color=BAND, lw=0, zorder=1)
axb.plot(xb, xb + gm(xb, DBM), c=INK, lw=1.2, zorder=3)
axb.plot(xb, xb + GM, c=TK, lw=0.9, ls="--", zorder=2)
pts(axb, LT, LT + GO, S0, S1, {"S1.0": (0, -10), "S1.1": (8, -24), "S1.2": (4, 9), "S1.3": (-5, 5), "S3.1": (0, -10), "S3.2": (6, -5)}, lead=("S1.1",))
bed(axb, lambda lt, g: (lt, lt + g), {"B8": (0, -9), "B14": (0, -9)})
axb.set(xlim=(-9.8, -5.8), ylim=(-9.8, -5.0), xlabel="initial log $T_0$ (m²/s)", ylabel="final log $T_1$ (m²/s)")
axb.set_xticks([-9, -8, -7, -6]); axb.set_yticks([-9, -8, -7, -6, -5])

# c
bb = np.logspace(np.log10(3), 2, 200)
for f, ls in ((10, "-."), (100, ":")):
    s_ = f**(1 / 3) - 1; m = s_ * bb <= 75; axc.plot(bb[m], s_ * bb[m], c=GREY, lw=0.8, ls=ls, zorder=1)
axc.axhspan(DBM - DBS, DBM + DBS, color=BAND, lw=0, zorder=1)
axc.axhline(DBM, c=INK, lw=1.2, zorder=3)
axc.text(3.4, DBM + DBS + 2, f"Δb = {DBM:.0f} ± {DBS:.0f} µm\nχ² = {chi_add:.1f}/5, p = {O['p_const_db']:.2f}", fontsize=5.8, color=INK,
         ha="left", va="bottom", linespacing=1.3)
pts(axc, B0, DB, None, SDB, {"S1.0": (-5, -6), "S1.1": (-6, -22), "S1.2": (0, 18), "S1.3": (6, -6), "S3.1": (0, -19), "S3.2": (6, -7)}, lead=("S1.1",))
bed(axc, lambda lt, g: (bum(lt), bum(lt + g) - bum(lt)), {"B8": (0, -9), "B14": (0, -9)})
axc.set_xscale("log"); axc.set(xlim=(3, 100), ylim=(0, 90), xlabel="initial hydraulic aperture $b_0$ (µm)", ylabel="added aperture Δ$b$ (µm)")

for ax, s in zip((axa, axb, axc), "abc"): ST.letter(ax, s, dx_mm=-11)
h = [L([], [], ls="", marker="o", ms=4.6, mfc=S1C, mec="black", mew=0.5, label="S1 fault patches"),
     L([], [], ls="", marker="D", ms=4.6, mfc=S3C, mec="black", mew=0.5, label="S3 fault patches"),
     L([], [], ls="", marker="s", ms=4.4, mfc=BEDC, mec="black", mew=0.5, label="BedrettoLab ST1 (not fitted)"),
     L([], [], c=INK, lw=1.2, label="additive model, constant Δb"), Patch(fc=BAND, ec="none", label="±1 s.e. of Δb"),
     L([], [], c=TK, lw=0.9, ls="--", label="constant gain (multiplicative)"),
     L([], [], c=GREY, lw=0.8, ls="-.", label="c: constant gain ×10, ×100 (dotted)")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=5.9, handlelength=2.0, columnspacing=1.6)
ST.save(fig, str(STEM))
