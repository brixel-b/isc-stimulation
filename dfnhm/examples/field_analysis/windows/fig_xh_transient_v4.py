"""fig_xh_transient_v4 (29 Dec 2026): fig_xh_transient_v3 rebuilt on the post-audit runs (out/xh_transient_v3: scen_v28, 9 networks,
v2 gains, gk9c pre-registration). Two rows: GK9o2m (bridges + gain-matched local opening, primary) and G2 (gain-matched local opening only).
Panels: Theis dlogT, dlogS, dlogD, onset dlogD_app, model vs field per cross-hole pair; model = median over networks, bars = 10-90 %
of networks (the pre-registered spread; v3 showed min-max). Colour and marker by source as in v3.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_xh_transient_v4.py"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_xh_transient_v4"); assert not os.path.exists(STEM + ".png")
IN = os.path.join(EX, "out", "xh_transient_v3"); SUM = json.load(open(os.path.join(IN, "summary.json"), encoding="utf-8"))["states"]
COL = {"inj1p1": "#e66101", "inj1p3": "#8fd18a", "inj1p4": "#2e8b3a", "inj2p4": "#0072B2", "inj2p5": "#56B4E9", "prp1p1": "#CC79A7", "prp1p2": "#882255", "prp1p3": "#999933", "prp2p2": "#222222"}
LAB = {"inj1p1": "INJ1-1 (S1.2)", "inj1p3": "INJ1-3 (S3.2)", "inj1p4": "INJ1-4 (S3.1)", "inj2p4": "INJ2-4", "inj2p5": "INJ2-5", "prp1p1": "PRP1-1", "prp1p2": "PRP1-2", "prp1p3": "PRP1-3", "prp2p2": "PRP2-2"}
MK = {k: ("o" if k.startswith("inj") else "s") for k in COL}
PAN = [("dT", "Theis Δlog T"), ("dS", "Theis Δlog S"), ("dD", "Theis Δlog D"), ("on", "onset Δlog D$_{app}$")]
ROWS = [("GK9o2m", "GK9o2m: bridges + local"), ("G2", "G2: local opening only")]
ST.apply(); INK, GREY = "#222222", "#9a9a9a"; fig = ST.figure(180, 112)
present = set()
for r, (state, rlab) in enumerate(ROWS):
    T = pd.read_csv(os.path.join(IN, f"pairs_{state}.csv")); S = SUM[state]["all"]
    y0 = 66 - r * 44
    axs = [ST.axes(fig, 12 + i * 43.5, y0, 34, 34) for i in range(4)]
    for i, (ax, (k, lab)) in enumerate(zip(axs, PAN)):
        V = T[np.isfinite(T[f"m_{k}"]) & np.isfinite(T[f"f_{k}"])]
        lim = (-1.0, 1.6) if k != "dS" else (-1.0, 1.0)
        ax.plot(lim, lim, c=GREY, lw=0.7, ls="--", zorder=0); ax.axhline(0, c=GREY, lw=0.5, zorder=0); ax.axvline(0, c=GREY, lw=0.5, zorder=0)
        for src, c in COL.items():
            U = V[V.source == src]
            if not len(U): continue
            present.add(src)
            ax.errorbar(U[f"f_{k}"], U[f"m_{k}"], yerr=[U[f"m_{k}"] - U[f"m_{k}_p10"], U[f"m_{k}_p90"] - U[f"m_{k}"]], fmt=MK[src], ms=3.4, mfc=c, mec="black", mew=0.4,
                        ecolor=c, elinewidth=0.6, capsize=0, alpha=0.9, zorder=3)
        s = S[k]; ax.set(xlim=lim, ylim=lim, xlabel=f"field {lab}" if r == 1 else "", ylabel="model" if i == 0 else "")
        if r == 0: ax.set_xticklabels([])
        ax.text(0.04, 0.96, f"n {s['n']}, ρ {s['rho']:.2f}\nmedian model {s['model_median']:+.2f}\nmedian field {s['field_median']:+.2f}", transform=ax.transAxes, ha="left", va="top",
                fontsize=5.2, color=INK, linespacing=1.25, zorder=10, bbox=dict(fc="white", ec="none", alpha=0.9, pad=0.6))
        ST.letter(ax, "abcdefgh"[r * 4 + i])
        if i == 0: ax.text(0.0, 1.13, rlab, transform=ax.transAxes, ha="left", va="bottom", fontsize=6.0, color=INK, fontweight="bold")
h = [L([], [], ls="", marker=MK[s], ms=4, mfc=c, mec="black", mew=0.4, label=LAB[s]) for s, c in COL.items() if s in present] + [L([], [], c=GREY, ls="--", lw=0.7, label="1:1")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=5, fontsize=5.6, handlelength=1.4, columnspacing=1.2)
ST.save(fig, STEM)
