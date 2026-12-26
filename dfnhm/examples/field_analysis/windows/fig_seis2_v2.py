"""v2: panel-a legend moved below the panels, HS4 label inside the axes, efficiency written as powers of ten. v1 notes follow.
Seismicity follow-ups (seis2_prereg.md; outputs out/seis2_v1): a, model bridges vs the projected event cloud (9 field-like networks);
b, seismic efficiency vs the adopted interval gain (six stimulations). Displays frozen outputs only.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_seis2_v1.py -> figures_out/paper/fig_seis2_v1.png"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seis2_v2"); assert not os.path.exists(STEM + ".png"); sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
D = os.path.join(EX, "out", "seis2_v1"); A = json.load(open(os.path.join(D, "a_rows.json"))); B = pd.read_csv(os.path.join(D, "b_table.csv")); S = json.load(open(os.path.join(D, "summary.json")))
ST.apply(); W, H = 180, 90; fig = ST.figure(W, H); a = ST.axes(fig, 16, 28, 70, 52); b = ST.axes(fig, 108, 28, 66, 52)
yy = np.arange(len(A))
for i, r in enumerate(A):
    a.plot([r["frac1_null"]], [i], "|", color="#8a8a8a", ms=8, mew=1.4); a.plot([r["frac1_bridge"]], [i], "o", color=ST.INK if r["p"] < 0.05 else "#b0b0b0", ms=4.5)
    a.plot([r["frac1_null"], r["frac1_bridge"]], [i, i], color="#c8c8c8", lw=0.8, zorder=0)
a.set_yticks(yy); a.set_yticklabels([f"network {r['seed']}" for r in A], fontsize=5.6); a.set_xlim(0, 1.05); a.set_xlabel("segments with an event within 1 m (fraction)", labelpad=1)
a.legend([plt.Line2D([], [], marker="o", ls="", color=ST.INK, ms=4.5), plt.Line2D([], [], marker="o", ls="", color="#b0b0b0", ms=4.5), plt.Line2D([], [], marker="|", ls="", color="#8a8a8a", ms=8, mew=1.4)],
         ["bridges (closer than null, p < 0.05)", "bridges (n.s.)", "distance-matched sealed segments"], fontsize=5.6, loc="upper left", bbox_to_anchor=(0.0, -0.16), ncol=3, frameon=False)
a.set_title(f"Model bridges lie inside the event cloud ({S['A']['n_p_lt_005']}/9)", fontsize=6.6, pad=3); ST.letter(a, "a")
COL = {"S1": "#e66101", "S3": "#2e8b3a"}
for _, r in B.iterrows():
    b.plot(r.log_eta, r.gain, "o" if r.zone.startswith("S1") else "D", color=COL[r.zone[:2]], ms=5.5, mec="white", mew=0.5)
    b.annotate(f"{r.hs} ({r.zone})", (r.log_eta, r.gain), xytext=((-30, -10) if r.hs == "HS4" else (4, 3)), textcoords="offset points", fontsize=5.4, color=ST.INK2)
b.set_xlabel("seismic efficiency log10(ΣM$_0$ / G V)"); b.set_ylabel("interval gain Δlog T (adopted refit)"); b.set_xlim(-6.4, -3.6); b.set_ylim(0, 2.4)
b.text(0.03, 0.04, f"ρ = {S['B']['rho']:.2f} (n = 6): no clear relation\nS1 median: η = $10^{{{S['B']['S1']['median_log_eta']:.1f}}}$, gain +{S['B']['S1']['median_gain']:.2f}\nS3 median: η = $10^{{{S['B']['S3']['median_log_eta']:.1f}}}$, gain +{S['B']['S3']['median_gain']:.2f}",
       transform=b.transAxes, fontsize=5.6, va="bottom")
b.set_title("S1 gained more with less seismic moment", fontsize=6.6, pad=3); ST.letter(b, "b")
fig.text(16 / W, 4 / H, "a: events projected within ±3 m of the model section; null = sealed segments matched in distance to the stimulated intervals (2000 draws).\nb: MA taken as Mw, G = 20 GPa (scales η only).", fontsize=5.2, color=ST.INK2)
ST.save(fig, STEM)
