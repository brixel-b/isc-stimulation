"""v2 (26 Dec): S3 labels moved off the curves, less space above the legend. Stimulation gain vs initial transmissivity: Grimsel ISC (6 stimulated intervals, adopted refit and original), BedrettoLab ST1
(Broker et al. 2024), lab hydroshearing (Meng et al. 2022; Ye & Ghassemi 2018), with constant-added-aperture curves
G = 3 log10(1 + db/b0), b0 = (12 mu T0/rho g)^(1/3), mu = 1.2e-3 Pa s. DESCRIPTIVE. Transmissivity is used (not k) because the other
datasets give T or aperture only. Inputs: out/additive_model_v1.json, out/additive_lab_v1.json, out/additive_ye_v1.json (all frozen).
Style of fig_dk_k0_stim_v1 (Bernard's reference). usage (from the repository root): python3 dfnhm/examples/field_analysis/windows/fig_gain_vs_t0_v2.py"""
import sys, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
import isc_style as ST
STEM = FIG / "fig_gain_vs_t0_v2"; assert not STEM.with_suffix(".png").exists()
ld = lambda f: json.loads((OUT / f).read_text(encoding="utf-8"))
A, LB, YE = ld("additive_model_v1.json"), ld("additive_lab_v1.json"), ld("additive_ye_v1.json")
INK, TK, GREY, BLUE = "#222222", "#555555", "#a8a8a8", "#2b7bba"; BED, MENG, YEC = "#E69F00", "#009E73", "#CC79A7"
PATCH = {"inj1p1": "S1.2", "inj1p2": "S1.1", "inj1p3": "S3.2", "inj1p4": "S3.1", "inj1p5": "S1.0", "inj2p1": "S1.3"}
ST.apply(); plt.rcParams.update({"mathtext.default": "it"})
fig = ST.figure(120, 104); ax = ST.axes(fig, 15, 27, 82, 72)
gm = lambda lt, db: 3*np.log10(1 + db*1e-6/np.cbrt(12*1.2e-3*10**lt/9810))
xs = np.linspace(-12.8, -5.8, 300)
for db, ls in ((53, "-"), (24, "--"), (3, ":")):
    y = gm(xs, db); m = y <= 2.75; ax.plot(xs[m], y[m], c=TK, lw=0.8, ls=ls, zorder=1)
    ax.text(-5.75, gm(-5.8, db) + (0.06 if db == 53 else (0.0 if db == 24 else -0.08)), f"Δb = {db} µm", fontsize=6.2, color=TK, va="center", ha="left")
ax.axhline(0, c=GREY, lw=0.7, zorder=1)
# lab: Meng et al. 2022 (ranges), Ye & Ghassemi 2018
for s, r in LB["specimens"].items():
    x0, x1 = r["logT0_range"]; g0, g1 = r["G_range"]; cens = s == "PS01-03"
    ax.plot([x0, x1], [r["G"]] * 2, c=MENG, lw=0.6, alpha=0.6, zorder=2); ax.plot([r["logT0"]] * 2, [max(g0, -1.45), min(g1, 2.75)], c=MENG, lw=0.6, alpha=0.6, zorder=2)
    ax.plot(r["logT0"], r["G"], ls="", marker="^", ms=5, mfc="white" if cens else MENG, mec=MENG if cens else "black", mew=0.6 if not cens else 1.0, zorder=4)
for s, r in YE["samples"].items():
    ax.plot(r["logT0_at8"], r["G_at8"], ls="", marker="v", ms=5, mfc=YEC, mec="black", mew=0.6, zorder=4)
# Bedretto
B = A["bedretto"]
for iv, lt, g in zip(B["intervals"], B["logT0"], B["G"]):
    re = iv in (8, 14); ax.plot(lt, g, ls="", marker="s", ms=4.6, mfc=BED if re else "white", mec="black" if re else BED, mew=0.6 if re else 1.0, zorder=4)
# Grimsel
G = A["grimsel"]
off = {"inj1p5": (6, -2), "inj1p2": (6, -4), "inj2p1": (6, 3), "inj1p3": (6, 0), "inj1p1": (6, 6), "inj1p4": (6, -6)}
for iv, lt, go, gr in zip(G["intervals"], G["logT0"], G["G_original"], G["G_refit"]):
    mk, ms = ("o", 6) if PATCH[iv].startswith("S1") else ("D", 5.4)
    ax.plot([lt] * 2, [go, gr], c=GREY, lw=0.8, zorder=3)
    ax.plot(lt, go, ls="", marker=mk, ms=ms, mfc="white", mec=GREY, mew=1.0, zorder=4)
    ax.plot(lt, gr, ls="", marker=mk, ms=ms, mfc=BLUE, mec="black", mew=0.6, zorder=5)
    dx, dy = off[iv]; ax.annotate(PATCH[iv], (lt, gr), xytext=(dx, dy), textcoords="offset points", fontsize=6.2, color=INK, ha="left" if dx > 0 else "right", va="center")
for sp in ax.spines.values(): sp.set_visible(True)
ax.set_xlim(-12.8, -5.8); ax.set_xticks([-12, -11, -10, -9, -8, -7, -6]); ax.set_ylim(-1.45, 2.75)
ax.set_xlabel("pre-stimulation log $T_0$ (m²/s)"); ax.set_ylabel("log($T_1/T_0$)")
H = [L([], [], ls="", marker="o", ms=6, mfc=BLUE, mec="black", mew=0.6, label="Grimsel ISC, refit (S1 patch)"), L([], [], ls="", marker="D", ms=5.4, mfc=BLUE, mec="black", mew=0.6, label="Grimsel ISC, refit (S3 patch)"),
     L([], [], ls="", marker="o", ms=6, mfc="white", mec=GREY, mew=1.0, label="Grimsel ISC, original value"), L([], [], ls="", marker="s", ms=4.6, mfc=BED, mec="black", mew=0.6, label="BedrettoLab ST1, reactivated"),
     L([], [], ls="", marker="s", ms=4.6, mfc="white", mec=BED, mew=1.0, label="BedrettoLab ST1, not reactivated"), L([], [], ls="", marker="^", ms=5, mfc=MENG, mec="black", mew=0.6, label="lab, Meng et al. 2022 (ranges)"),
     L([], [], ls="", marker="v", ms=5, mfc=YEC, mec="black", mew=0.6, label="lab, Ye & Ghassemi 2018"), L([], [], c=TK, lw=0.8, ls="--", label="constant added aperture Δb")]
fig.legend(handles=H, loc="lower center", ncol=2, fontsize=6.2, frameon=False, bbox_to_anchor=(0.5, 0.0))
ST.save(fig, str(STEM))
