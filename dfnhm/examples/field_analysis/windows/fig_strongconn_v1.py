"""fig_strongconn_v1 (28 Dec 2026; results of the pre-registered strongconn test): median over the 9 networks of the changes (vs pre') for
the INJ2-4 test as the channel aperture b_c increases (GK9o = no channel), with the field values at the right. a: dp/q at 1200 s;
b: onset. From out/strongconn_v1/per_network.csv. usage (from dfnhm/examples/field_analysis/windows): python3 fig_strongconn_v1.py"""
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
T = pd.read_csv(os.path.join(EX, "out", "strongconn_v1", "per_network.csv")); S = json.load(open(os.path.join(EX, "out", "strongconn_v1", "summary_v1.json"), encoding="utf-8"))
ST_ = ["post", "c60", "c100", "c150", "c250", "c400"]; XL = ["GK9o", "60", "100", "150", "250", "400"]; x = np.arange(len(ST_)); F = S["field"]
med = lambda k: [float(np.nanmedian(T[T.state == s][k])) for s in ST_]
ST.apply(); INK, GREY = "#222222", "#9a9a9a"
fig = ST.figure(180, 62); axs = [ST.axes(fig, 14, 13, 62, 42), ST.axes(fig, 106, 13, 62, 42)]
A = [("rise", "INJ1-1/INJ1-2 (calibration)", "#e66101", 1.15), ("inj15_r", "INJ1-5 (held out)", "#7b3294", F["inj15_r1200"]),
     ("prp_r", "PRP1-2", "#0072B2", F["prp_r1200"]), ("inj21_r", "INJ2-1", "#2e8b3a", F["inj21_r1200"])]
B = [("prp_on", "INJ2-4 → PRP1-2 (primary)", "#0072B2", F["prp_on"]), ("rev_on", "PRP1-2 → INJ2-4 (reverse)", "#56B4E9", F["rev_on"]),
     ("inj15_on", "INJ2-4 → INJ1-5", "#7b3294", F["inj15_on"])]
for ax, L, yl in ((axs[0], A, "Δlog dp/q at 1200 s (post − pre)"), (axs[1], B, "Δlog onset (positive = earlier)")):
    for k, lab, c, fv in L:
        ax.plot(x, med(k), c=c, lw=1.1, marker="o", ms=3, label=lab); ax.plot(len(ST_) - 0.2, fv, marker="D", ms=4.2, mfc=c, mec=INK, mew=0.5, ls="")
    ax.axhline(0, c=GREY, lw=0.5); ax.axvline(len(ST_) - 0.55, c=GREY, lw=0.5, ls=":")
    ax.set_xticks(list(x) + [len(ST_) - 0.2]); ax.set_xticklabels(XL + ["field"], fontsize=6); ax.set_xlim(-0.4, len(ST_) + 0.1)
    ax.set_xlabel("channel aperture b$_c$ (µm)"); ax.set_ylabel(yl); ax.tick_params(labelsize=6)
axs[0].legend(loc="upper left", fontsize=5.4, frameon=False, ncol=1); axs[1].legend(loc="upper left", fontsize=5.4, frameon=False, ncol=1)
axs[0].set_ylim(-0.6, 1.5); axs[1].set_ylim(-0.6, 1.0)
for i, ax in enumerate(axs): ST.letter(ax, "ab"[i], dx_mm=-11)
fig.text(0.5, 1.5 / 62, f"medians of 9 networks; diamonds: field (16 Mar test); registered verdict: {S['verdict'].lower()} (under-calibrated in {len(S['under_calibrated'])} of 9 networks)",
         ha="center", va="bottom", fontsize=5.8, color=INK)
ST.save(fig, os.path.join(os.environ.get("XHM_DRYDIR") or os.path.join(ROOT, "figures_out", "paper"), "fig_strongconn_v1")); plt.close(fig)
