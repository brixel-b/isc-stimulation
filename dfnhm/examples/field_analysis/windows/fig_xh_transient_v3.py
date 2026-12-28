"""fig_xh_transient_v3 (28 Dec 2026, DESCRIPTIVE; Bernard 09:10): fig_xh_transient_v2 layout with ALL usable pairs (out/xh_transient_v2, every
source with field cross-hole tests); colour and marker by source (INJ circles, PRP squares). Earlier note: v1 statistics text crossed lines. model vs field changes for the transient constant-rate cross-hole tests from
INJ1-4, INJ1-1 and INJ2-4 (out/xh_transient_v1/pairs.csv). Panels: Theis dlogT, dlogS, dlogD, onset dlogD_app. Model = median over the
9 field-like networks (pre' -> GK9o with the new gains), bars = min-max over networks; field Theis (fitted before and after) and onset.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_xh_transient_v3.py"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_xh_transient_v3"); assert not os.path.exists(STEM + ".png")
T = pd.read_csv(os.path.join(EX, "out", "xh_transient_v2", "pairs.csv")); S = json.load(open(os.path.join(EX, "out", "xh_transient_v2", "summary.json"), encoding="utf-8"))["sources"]["all"]
COL = {"inj1p1": "#e66101", "inj1p3": "#8fd18a", "inj1p4": "#2e8b3a", "inj2p4": "#0072B2", "inj2p5": "#56B4E9", "prp1p1": "#CC79A7", "prp1p2": "#882255", "prp1p3": "#999933", "prp2p2": "#222222"}
LAB = {"inj1p1": "INJ1-1 (S1.2)", "inj1p3": "INJ1-3 (S3.2)", "inj1p4": "INJ1-4 (S3.1)", "inj2p4": "INJ2-4", "inj2p5": "INJ2-5", "prp1p1": "PRP1-1", "prp1p2": "PRP1-2", "prp1p3": "PRP1-3", "prp2p2": "PRP2-2"}
MK = {k: ("o" if k.startswith("inj") else "s") for k in COL}
PAN = [("dT", "Theis Δlog T"), ("dS", "Theis Δlog S"), ("dD", "Theis Δlog D"), ("on", "onset Δlog D$_{app}$")]
ST.apply(); INK, GREY = "#222222", "#9a9a9a"; fig = ST.figure(180, 62); axs = [ST.axes(fig, 12 + i * 43.5, 22, 34, 34) for i in range(4)]
for ax, (k, lab) in zip(axs, PAN):
    V = T[np.isfinite(T[f"m_{k}"]) & np.isfinite(T[f"f_{k}"])]
    lim = (-1.0, 1.6) if k != "dS" else (-1.0, 1.0)
    ax.plot(lim, lim, c=GREY, lw=0.7, ls="--", zorder=0); ax.axhline(0, c=GREY, lw=0.5, zorder=0); ax.axvline(0, c=GREY, lw=0.5, zorder=0)
    for src, c in COL.items():
        U = V[V.source == src]
        ax.errorbar(U[f"f_{k}"], U[f"m_{k}"], yerr=[U[f"m_{k}"] - U[f"m_{k}_lo"], U[f"m_{k}_hi"] - U[f"m_{k}"]], fmt=MK[src], ms=3.4, mfc=c, mec="black", mew=0.4, ecolor=c, elinewidth=0.6, capsize=0, alpha=0.9, zorder=3)
    s = S[k]; ax.set(xlim=lim, ylim=lim, xlabel=f"field {lab}", ylabel="model" if k == "dT" else "")
    ax.text(0.04, 0.96, f"n {s['n']}, ρ {s['rho']:.2f}\nmedian model {s['model_median']:+.2f}\nmedian field {s['field_median']:+.2f}", transform=ax.transAxes, ha="left", va="top", fontsize=5.2, color=INK, linespacing=1.25, zorder=10,
            bbox=dict(fc="white", ec="none", alpha=0.9, pad=0.6))
for ax, l in zip(axs, "abcd"): ST.letter(ax, l)
h = [L([], [], ls="", marker=MK[s], ms=4, mfc=c, mec="black", mew=0.4, label=LAB[s]) for s, c in COL.items()] + [L([], [], c=GREY, ls="--", lw=0.7, label="1:1")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=5, fontsize=5.6, handlelength=1.4, columnspacing=1.2)
ST.save(fig, STEM)
