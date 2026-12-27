"""v12 (27 Dec 2026): S1.0 leader label moved inside the axes (v11 touched the left spine).
v11 (27 Dec 2026): S1.0 label in a placed in free space with a leader line.
v10 (27 Dec 2026): S1.0 label (a) moved off curve; gain rays in b identified by line style in the legend (no in-panel text).
v9 (27 Dec 2026): labels S1.0, S1.3 (a) and S1.2 (b) moved off curves and lines; x10 label inside the axes.
v8 (27 Dec 2026): b on a log aperture axis (clustered S1 points spread out), labels moved off markers, tighter layout.
v7 (27 Dec 2026): transmissivity gain and added aperture vs initial state, two Grimsel datasets. DESCRIPTIVE, not pre-registered.
a: log(T1/T0) vs log T0; b: added aperture db = b1 - b0 vs initial aperture b0, b = (12 mu T / rho g)^(1/3), mu = 1.2e-3 Pa s.
Grimsel A (filled, labelled): HS injection interval (1-2 m straddle), before / after each HS, Krietsch (2020) thesis Table 6.1
  (low-pressure pulse and constant-rate tests analysed with nSight, Krietsch section 6.3.2); isc_in/src/data/hs_injection.csv.
Grimsel B (hollow, joined to A by a thin line): monitoring packer intervals (2-12.5 m), Jan vs Mar 2017 pulse tests,
  log T0 = original pre fits, gain = equal-compliance refit (out/additive_model_v1.json, adopted refit).
BedrettoLab ST1 reactivated intervals 8 and 14 (Broker et al. 2024), as in v6.
a: curves of constant added aperture (10, 30, 60 um). b: rays of constant gain (x10 dash-dot, x100 dotted) = multiplicative model; horizontal = additive.
Palette: S1 #e66101, S3 #2e8b3a (paper). usage (from the repository root): python3 dfnhm/examples/field_analysis/windows/fig_gain_vs_t0_v12.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
import isc_style as ST

STEM = FIG / "fig_gain_vs_t0_v12"; assert not STEM.with_suffix(".png").exists()
INK, TK, GREY = "#222222", "#555555", "#a8a8a8"; S1C, S3C, BED = "#e66101", "#2e8b3a", "#0072B2"
C = 1000 * 9.81 / (12 * 1.2e-3); bum = lambda lt: np.cbrt(10.0**np.asarray(lt) / C) * 1e6
H = pd.read_csv(FIELD_DATA / "hs_injection.csv", encoding="utf-8")
M = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))
G = M["grimsel"]; mon = {iv: (lt, g) for iv, lt, g in zip(G["intervals"], G["logT0"], G["G_refit"])}
B = M["bedretto"]; bed = [(iv, lt, g) for iv, lt, g in zip(B["intervals"], B["logT0"], B["G"]) if iv in (8, 14)]
OFF = {"S1.0": (-6, 6), "S1.1": (6, 4), "S1.2": (6, 4), "S1.3": (5, 6), "S3.1": (-7, 3), "S3.2": (-7, 4)}
OFFb = {"S1.0": (-5, -2), "S1.1": (5, 4), "S1.2": (5, -6), "S1.3": (-5, 2), "S3.1": (5, 5), "S3.2": (5, 5)}

ST.apply(); plt.rcParams.update({"mathtext.default": "it"})
fig = ST.figure(160, 84); axa, axb = ST.axes(fig, 15, 26, 58, 52), ST.axes(fig, 95, 26, 58, 52)

# a
xs = np.linspace(-10.6, -5.6, 300)
for db, ls in ((10, ":"), (30, "--"), (60, "-")):
    y = 3 * np.log10(1 + db / bum(xs)); m = y <= 3.6
    axa.plot(xs[m], y[m], c=TK, lw=0.7, ls=ls, zorder=1)
    axa.text(-5.55, 3 * np.log10(1 + db / bum(-5.6)), f"{db} µm", fontsize=6, color=TK, va="center", ha="left")
axa.axhline(0, c=GREY, lw=0.6, zorder=0)
for _, r in H.iterrows():
    c = S1C if r.shear_zone.startswith("S1") else S3C; mk = "o" if r.shear_zone.startswith("S1") else "D"
    lt0, g = np.log10(r.T_pre), np.log10(r.T_post / r.T_pre); ltm, gm = mon[r.interval]
    axa.plot([lt0, ltm], [g, gm], c=c, lw=0.5, alpha=0.5, zorder=2)
    axa.plot(ltm, gm, ls="", marker=mk, ms=4.6, mfc="white", mec=c, mew=0.9, zorder=3)
    axa.plot(lt0, g, ls="", marker=mk, ms=5.0, mfc=c, mec="black", mew=0.5, zorder=4)
    lead = r.shear_zone == "S1.0"
    axa.annotate(r.shear_zone, (lt0, g), xytext=(-13, -19) if lead else OFF[r.shear_zone], textcoords="offset points", fontsize=6, color=INK,
                 ha="right" if (lead or OFF[r.shear_zone][0] < 0) else "left", va="center",
                 arrowprops=dict(arrowstyle="-", color=TK, lw=0.4, shrinkA=1, shrinkB=3) if lead else None)
for iv, lt, g in bed: axa.plot(lt, g, ls="", marker="s", ms=4.8, mfc=BED, mec="black", mew=0.5, zorder=4)
axa.set(xlim=(-10.6, -5.6), ylim=(-0.25, 3.6), xlabel="initial log $T_0$ (m²/s)", ylabel="gain log($T_1/T_0$)")
axa.set_xticks([-10, -9, -8, -7, -6])

# b
bb = np.logspace(np.log10(2), 2, 200)
for f, ls in ((10, "-."), (100, ":")):
    sl = f**(1 / 3) - 1; m = sl * bb <= 85; axb.plot(bb[m], sl * bb[m], c=GREY, lw=0.8, ls=ls, zorder=1)
axb.axhline(0, c=GREY, lw=0.6, zorder=0)
for _, r in H.iterrows():
    c = S1C if r.shear_zone.startswith("S1") else S3C; mk = "o" if r.shear_zone.startswith("S1") else "D"
    b0, b1 = bum(np.log10(r.T_pre)), bum(np.log10(r.T_post)); ltm, gm = mon[r.interval]; m0 = bum(ltm); m1 = bum(ltm + gm)
    axb.plot([b0, m0], [b1 - b0, m1 - m0], c=c, lw=0.5, alpha=0.5, zorder=2)
    axb.plot(m0, m1 - m0, ls="", marker=mk, ms=4.6, mfc="white", mec=c, mew=0.9, zorder=3)
    axb.plot(b0, b1 - b0, ls="", marker=mk, ms=5.0, mfc=c, mec="black", mew=0.5, zorder=4)
    axb.annotate(r.shear_zone, (b0, b1 - b0), xytext=OFFb[r.shear_zone], textcoords="offset points", fontsize=6, color=INK, ha="right" if OFFb[r.shear_zone][0] < 0 else "left", va="center")
for iv, lt, g in bed:
    b0 = bum(lt); axb.plot(b0, bum(lt + g) - b0, ls="", marker="s", ms=4.8, mfc=BED, mec="black", mew=0.5, zorder=4)
axb.set_xscale("log"); axb.set(xlim=(2, 100), ylim=(-8, 90), xlabel="initial hydraulic aperture $b_0$ (µm)", ylabel="added aperture Δ$b$ (µm)")

for ax, s in zip((axa, axb), "ab"): ST.letter(ax, s)
h = [L([], [], ls="", marker="o", ms=5, mfc=S1C, mec="black", mew=0.5, label="S1, HS interval (Krietsch 2020)"),
     L([], [], ls="", marker="D", ms=5, mfc=S3C, mec="black", mew=0.5, label="S3, HS interval (Krietsch 2020)"),
     L([], [], ls="", marker="o", ms=4.6, mfc="white", mec=TK, mew=0.9, label="same zone, monitoring interval (this study)"),
     L([], [], ls="", marker="s", ms=4.8, mfc=BED, mec="black", mew=0.5, label="BedrettoLab ST1, reactivated intervals"),
     L([], [], c=TK, lw=0.7, ls="--", label="a: constant added aperture"),
     L([], [], c=GREY, lw=0.8, ls="-.", label="b: constant gain ×10 in $T$"),
     L([], [], c=GREY, lw=0.8, ls=":", label="b: constant gain ×100 in $T$")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=5.9, handlelength=2.0, columnspacing=1.4)
ST.save(fig, str(STEM))
