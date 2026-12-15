"""Paper Fig. 5 (draft v3, 15 Dec 2026; v3: remaining text overlaps fixed (Σ row, ρ label, g legend, b note); v2: x labels HS only (intervals in caption), shorter titles, zero values marked, seismogenic index printed inside the axes): per stimulation, hydraulic change vs seismicity and deformation. FIELD DATA only; post hoc, descriptive (n = 6, HS5 without seismic share).
Sources: figures_out/seismic_share_vs_connectivity.csv (Villiger et al. 2020 Table 3.1: located events, seismogenic index, seismic share;
Krietsch thesis Table 6.1: local dlogT and jacking-pressure change; FLD3 couplings gained/lost), cumulative slip ranges from Krietsch thesis
Table 6.1 (typed in below), INJ2-4 -> stimulated-interval pairs from out/field_window_check/refit.csv (dlogD, identical windows) and
out/field_boundary/pairs.csv (dlog t_b)."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
H = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(H, ".."))
OUT = sys.argv[1]
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
plt.rcParams.update({"font.size": 7, "axes.edgecolor": "#8a8a8a", "axes.linewidth": 0.7, "axes.titleweight": "bold", "axes.titlesize": 7.2, "axes.titlelocation": "left"})
T = pd.read_csv(os.path.join(EX, "figures_out", "seismic_share_vs_connectivity.csv")).set_index("stim")
SLIP = {"HS2": (0.9, 1.1), "HS4": (0.6, 1.6), "HS5": (np.nan, np.nan), "HS3": (1.1, 1.4), "HS8": (0.2, 0.8), "HS1": (0.7, 0.8)}   # mm, Krietsch Table 6.1 (HS5 unclear)
RF = pd.read_csv(os.path.join(EX, "out", "field_window_check", "refit.csv")).set_index("pair")
BT = pd.read_csv(os.path.join(EX, "out", "field_boundary", "pairs.csv")).set_index("pair")
ORD = ["HS1", "HS2", "HS3", "HS8", "HS4", "HS5"]; ZC = {"S1": "#e66101", "S3": "#2e8b3a"}
col = [ZC[T.loc[h, "zone"]] for h in ORD]; x = np.arange(len(ORD))
lab = ORD
fig, axs = plt.subplots(2, 4, figsize=(180/25.4, 112/25.4)); axs = axs.ravel()
def cat(ax, title, ylab):
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=6); ax.set_title(title); ax.set_ylabel(ylab)
    ax.axvspan(3.5, 5.6, color="#eef6ee", zorder=0); ax.set_xlim(-0.6, 5.6)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
def na(ax, i, y=0.05): ax.text(x[i], y, "n/a", ha="center", fontsize=5.5, color="#777777", transform=ax.get_xaxis_transform())
# a events + seismogenic index
ax = axs[0]; v = T.loc[ORD, "located_events"].values; ax.bar(x, v, color=col, width=0.6); ax.set_yscale("log"); ax.set_ylim(10, 6e4)
for i, h in enumerate(ORD): ax.text(x[i], 0.95, f"{T.loc[h, 'seismogenic_index']:.1f}", ha="center", fontsize=5.3, transform=ax.get_xaxis_transform())
cat(ax, "a. Located events", "count (log)"); ax.set_title("a. Located events\n(top: seismogenic index Σ)", fontsize=7)
# b seismic share
ax = axs[1]; v = 100*T.loc[ORD, "seismic_share"].values; ax.bar(x, np.nan_to_num(v), color=col, width=0.6); na(ax, ORD.index("HS5")); cat(ax, "b. Seismic share of\ndeformation", "%")
ax.text(0.97, 0.92, "uncertain,\npossibly > ×10", transform=ax.transAxes, fontsize=5.5, color="#555555", ha="right", va="top")
# c slip
ax = axs[2]
for i, h in enumerate(ORD):
    lo, hi = SLIP[h]
    if np.isnan(lo): na(ax, i); continue
    ax.plot([x[i]]*2, [lo, hi], c=col[i], lw=4, solid_capstyle="butt")
cat(ax, "c. Cumulative slip\n(ATV, range)", "mm"); ax.set_ylim(0, 1.8)
# d jacking
ax = axs[3]; v = T.loc[ORD, "field_djacking_MPa"].values; ax.bar(x, v, color=col, width=0.6); ax.axhline(0, c="#8a8a8a", lw=0.6); cat(ax, "d. Jacking-pressure\nchange", "MPa")
for i in np.where(v == 0)[0]: ax.text(x[i], -0.08, "0", ha="center", va="top", fontsize=5.5, color="#555555")
# e local dlogT
ax = axs[4]; v = T.loc[ORD, "field_dlogT_local"].values; ax.bar(x, v, color=col, width=0.6); cat(ax, "e. Transmissivity gain\nat the interval", "Δlog T")
for i in np.where(v == 0)[0]: ax.text(x[i], 0.05, "0", ha="center", fontsize=5.5, color="#555555")
# f couplings gained / lost
ax = axs[5]; g = T.loc[ORD, "field_gained"].values; l = T.loc[ORD, "field_lost"].values
ax.bar(x, g, color=col, width=0.6); ax.bar(x, -l, color="#9a9a9a", width=0.6); ax.axhline(0, c="#8a8a8a", lw=0.6)
cat(ax, "f. Couplings gained\n(grey: lost)", "pairs"); ax.set_ylim(-2, 12)
# g INJ2-4 -> interval
ax = axs[6]
for i, h in enumerate(ORD):
    p = f"inj2p4>{T.loc[h, 'interval']}"
    dD = RF.loc[p, "dlogD_common"] if p in RF.index and bool(RF.loc[p, "usable"]) else np.nan
    dt = BT.loc[p, "dlogtb1"] if p in BT.index else np.nan
    if np.isnan(dD) and np.isnan(dt): na(ax, i); continue
    ax.bar(x[i] - 0.16, dD, width=0.3, color=col[i]); ax.bar(x[i] + 0.16, dt, width=0.3, color="white", edgecolor=col[i], lw=0.9)
cat(ax, "g. INJ2-4 → stimulated\ninterval", "log10 change"); ax.set_ylim(0, 1.2)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(fc="#555555", label="Δlog D"), Patch(fc="white", ec="#555555", label="Δlog t_b (earlier)")], fontsize=5.5, frameon=False, loc="upper left")
# h scatter
ax = axs[7]; si = T.loc[ORD, "seismogenic_index"].values; dT = T.loc[ORD, "field_dlogT_local"].values
ax.scatter(si, dT, c=col, s=22, zorder=3)
for i, h in enumerate(ORD): ax.text(si[i] + 0.12, dT[i] + 0.06, h, fontsize=5.5)
rho = spearmanr(si, dT).correlation; ax.text(0.97, 0.45, f"ρ = {rho:.2f} (n = 6)", transform=ax.transAxes, ha="right", va="top", fontsize=5.8)
ax.set_xlabel("seismogenic index Σ"); ax.set_ylabel("Δlog T at the interval"); ax.set_title("h. Δlog T vs\nseismogenic index")
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.legend(handles=[Patch(fc=ZC["S1"], label="S1 (ductile) fault-zone stimulations"), Patch(fc=ZC["S3"], label="S3 (brittle-ductile) fault-zone stimulations, shaded")],
           loc="lower center", ncol=2, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=(0, 0.04, 1, 1), h_pad=1.2, w_pad=0.8)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf"); print("saved", OUT, "rho", round(rho, 3))
