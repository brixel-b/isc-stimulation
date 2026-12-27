"""fig_gain_aperture_mon v3 (27 Dec 2026): gain rays in b stop at 78 um so the S1.2 label is clear.
v2 (27 Dec 2026): labels moved off curves and markers, a trimmed to the data range (-9.8 to -5.8).
v1 (27 Dec 2026): as fig_gain_vs_t0_v12 but with Bernard's data only (monitoring packer intervals, 2-12.5 m,
Jan vs Mar 2017 pulse tests). DESCRIPTIVE, not pre-registered. No Krietsch (2020) HS-interval values, no Bedretto.
a: log(T1/T0) vs log T0; b: added aperture db = b1 - b0 vs initial aperture b0, b = (12 mu T / rho g)^(1/3), mu = 1.2e-3 Pa s.
Filled: adopted equal-compliance refit of the pulse tests (gain); hollow grey: original fits; log T0 = original pre fits in both
(out/additive_model_v1.json). Zone of each interval from isc_in/src/data/hs_injection.csv. Interval lengths: INJ1.P1 7 m, INJ2.P1 12.5 m.
a: constant added aperture 10/30/60 um; b: constant gain x10 (dash-dot) and x100 (dotted). Palette S1 #e66101, S3 #2e8b3a.
usage (from the repository root): python3 dfnhm/examples/field_analysis/windows/fig_gain_aperture_mon_v3.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
import isc_style as ST

STEM = FIG / "fig_gain_aperture_mon_v3"; assert not STEM.with_suffix(".png").exists()
INK, TK, GREY = "#222222", "#555555", "#a8a8a8"; S1C, S3C = "#e66101", "#2e8b3a"
C = 1000 * 9.81 / (12 * 1.2e-3); bum = lambda lt: np.cbrt(10.0**np.asarray(lt) / C) * 1e6
Z = dict(pd.read_csv(FIELD_DATA / "hs_injection.csv", encoding="utf-8")[["interval", "shear_zone"]].values)
G = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]
rows = [(Z[iv], lt, gr, go) for iv, lt, gr, go in zip(G["intervals"], G["logT0"], G["G_refit"], G["G_original"])]
OFF = {"S1.0": (6, -3), "S1.1": (6, -3), "S1.2": (0, 8), "S1.3": (6, -4), "S3.1": (-6, -7), "S3.2": (0, -8)}
OFFb = {"S1.0": (-5, 5), "S1.1": (6, -8), "S1.2": (0, 8), "S1.3": (5, -3), "S3.1": (-5, -3), "S3.2": (5, -3)}

ST.apply(); plt.rcParams.update({"mathtext.default": "it"})
fig = ST.figure(160, 80); axa, axb = ST.axes(fig, 15, 22, 58, 52), ST.axes(fig, 95, 22, 58, 52)

xs = np.linspace(-9.8, -5.8, 300)
for db, ls in ((10, ":"), (30, "--"), (60, "-")):
    y = 3 * np.log10(1 + db / bum(xs)); m = y <= 2.8
    axa.plot(xs[m], y[m], c=TK, lw=0.7, ls=ls, zorder=1)
    axa.text(-5.75, 3 * np.log10(1 + db / bum(-5.8)), f"{db} µm", fontsize=6, color=TK, va="center", ha="left")
axa.axhline(0, c=GREY, lw=0.6, zorder=0)
bb = np.logspace(np.log10(2), 2, 200)
for f, ls in ((10, "-."), (100, ":")):
    sl = f**(1 / 3) - 1; m = sl * bb <= 78; axb.plot(bb[m], sl * bb[m], c=GREY, lw=0.8, ls=ls, zorder=1)
axb.axhline(0, c=GREY, lw=0.6, zorder=0)
for z, lt, gr, go in rows:
    c = S1C if z.startswith("S1") else S3C; mk = "o" if z.startswith("S1") else "D"
    axa.plot([lt, lt], [gr, go], c=GREY, lw=0.7, zorder=2)
    axa.plot(lt, go, ls="", marker=mk, ms=4.6, mfc="white", mec=GREY, mew=0.9, zorder=3)
    axa.plot(lt, gr, ls="", marker=mk, ms=5.0, mfc=c, mec="black", mew=0.5, zorder=4)
    axa.annotate(z, (lt, gr), xytext=OFF[z], textcoords="offset points", fontsize=6, color=INK, ha="right" if OFF[z][0] < 0 else ("center" if OFF[z][0] == 0 else "left"), va="center")
    b0 = bum(lt); dr, do = bum(lt + gr) - b0, bum(lt + go) - b0
    axb.plot([b0, b0], [dr, do], c=GREY, lw=0.7, zorder=2)
    axb.plot(b0, do, ls="", marker=mk, ms=4.6, mfc="white", mec=GREY, mew=0.9, zorder=3)
    axb.plot(b0, dr, ls="", marker=mk, ms=5.0, mfc=c, mec="black", mew=0.5, zorder=4)
    axb.annotate(z, (b0, dr), xytext=OFFb[z], textcoords="offset points", fontsize=6, color=INK, ha="right" if OFFb[z][0] < 0 else ("center" if OFFb[z][0] == 0 else "left"), va="center")
axa.set(xlim=(-9.8, -5.8), ylim=(-0.25, 2.8), xlabel="initial log $T_0$ (m²/s)", ylabel="gain log($T_1/T_0$)"); axa.set_xticks([-9, -8, -7, -6])
axb.set_xscale("log"); axb.set(xlim=(2, 100), ylim=(-8, 90), xlabel="initial hydraulic aperture $b_0$ (µm)", ylabel="added aperture Δ$b$ (µm)")
for ax, s in zip((axa, axb), "ab"): ST.letter(ax, s)
h = [L([], [], ls="", marker="o", ms=5, mfc=S1C, mec="black", mew=0.5, label="S1, monitoring interval, refit"),
     L([], [], ls="", marker="D", ms=5, mfc=S3C, mec="black", mew=0.5, label="S3, monitoring interval, refit"),
     L([], [], ls="", marker="o", ms=4.6, mfc="white", mec=GREY, mew=0.9, label="original fit"),
     L([], [], c=TK, lw=0.7, ls="--", label="a: constant added aperture"),
     L([], [], c=GREY, lw=0.8, ls="-.", label="b: constant gain ×10 in $T$"),
     L([], [], c=GREY, lw=0.8, ls=":", label="b: constant gain ×100 in $T$")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=5.9, handlelength=2.0, columnspacing=1.4)
ST.save(fig, str(STEM))
