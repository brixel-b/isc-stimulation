"""v3 (15 Dec 2026): panel-c legend moved to the upper right (overlapped the HS8 curve). v2: axes, spines and ticks in the style of fig_spacetime_v4 (Bernard). Figure for the pre-registered cross-hole responses during the stimulations (run from isc_in/src)."""
import sys, glob, numpy as np, pandas as pd, h5py, matplotlib; matplotlib.use("Agg"); import matplotlib.ticker; import matplotlib.pyplot as plt
SRC, CSV, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
SPC, INK2 = "#8a8a8a", "#6b6b6b"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "xtick.minor.width": 0.5, "ytick.minor.width": 0.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5})   # v2: spine and tick style of fig_spacetime_v4
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
C = {"HS2": "#de77ae", "HS4": "#8073ac", "HS5": "#542788", "HS3": "#c51b7d", "HS8": "#8e0152", "HS1": "#f1b6da"}
R = pd.read_csv(CSV); P = R[R.kind == "PRP"]
fig, ax = plt.subplots(1, 3, figsize=(180/25.4, 62/25.4), gridspec_kw=dict(width_ratios=[1.1, 0.9, 1.1], wspace=0.45))
fig.subplots_adjust(left=0.07, right=0.985, top=0.88, bottom=0.2)
# a. normalised response vs distance
a = ax[0]; Pr = P[P.resp]; b = np.polyfit(np.log10(Pr.dist), np.log10(Pr.r), 1)
for hs in ORDER:
    g = P[P.hs == hs]; a.scatter(g.dist, g.r.clip(lower=1e-4), s=16 if hs == "HS8" else 11, c=C[hs], edgecolor="k" if hs == "HS8" else "white", lw=0.5, label=hs, zorder=3)
xx = np.logspace(np.log10(4), np.log10(25), 20); a.plot(xx, 10**np.polyval(b, np.log10(xx)), c=INK2, lw=0.8, ls="--")
a.axhline(0.01/7, c="0.8", lw=0.5)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(4, 25); a.set_ylim(1e-4, 1.5)
a.set_xticks([5, 10, 20]); a.set_xticklabels(["5", "10", "20"]); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.set_xlabel("distance to injection interval (m)"); a.set_ylabel("Δp$_{max}$ / Δp$_{inj}$ (PRP intervals)")
a.legend(fontsize=5.5, frameon=False, ncol=3, loc="lower left", handletextpad=0.1, columnspacing=0.6)
a.text(0.97, 0.97, f"fit: slope {b[0]:.1f}", transform=a.transAxes, ha="right", va="top", fontsize=6, color=INK2)
# b. residual per stimulation
a = ax[1]; rng = np.random.default_rng(1)
for i, hs in enumerate(ORDER):
    r = P[(P.hs == hs)].resid.dropna().values; a.scatter(i + rng.uniform(-0.12, 0.12, len(r)), r, s=10, c=C[hs], edgecolor="white", lw=0.4, zorder=3)
    a.plot([i - 0.25, i + 0.25], [np.median(r)]*2, c="k", lw=1.4, zorder=4); a.text(i, 1.55, f"{(P.hs == hs).sum() and int(P[P.hs == hs].resp.sum())}/7", ha="center", fontsize=5.5, color=INK2)
a.axhline(0, c="0.75", lw=0.6); a.set_xticks(range(6)); a.set_xticklabels(ORDER); a.set_ylim(-1.4, 1.7)
a.set_ylabel("residual to distance fit (log$_{10}$)"); a.text(0.0, 1.03, "responding PRP intervals:", transform=a.transAxes, fontsize=5.5, color=INK2, va="bottom")
# c. passive INJ interval during each test
a = ax[2]
for hs in ORDER:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0], usecols=["time_datenum", "cleaned_flow_lpm"])
    t0, t1 = d.time_datenum.iloc[0], d.time_datenum.iloc[-1]; tq0 = d.time_datenum.values[np.argmax(d.cleaned_flow_lpm.values > 1)]
    with h5py.File(glob.glob(f"{SRC}/{hs}/{hs}/Pressure_monitoring/*.mat")[0], "r") as h:
        ti = h["time_inj"][0]; m = (ti >= t0) & (ti <= t1); p = h["pressure_obs"][0][m]; t = ti[m]
    p = pd.Series(p).rolling(31, center=True, min_periods=1).median().values; p = p - np.nanmedian(p[t < t[0] + 120/86400])
    a.plot((t - tq0)*24, p, c=C[hs], lw=1.3 if hs == "HS8" else 0.8, label=hs)
a.set_xlim(-0.2, 6.5); a.set_xlabel("time since injection start (h)"); a.set_ylabel("Δp, passive INJ interval (MPa)")
a.legend(fontsize=5.5, frameon=False, loc="upper right", ncol=2, handlelength=1.2, columnspacing=0.6)
for a, l in zip(ax, "abc"):
    a.text(-0.22, 1.04, l + ".", transform=a.transAxes, fontweight="bold", fontsize=9, va="bottom")
    for k in ("top", "right"): a.spines[k].set_visible(False)
import os
for e in (".png", ".pdf"): assert not os.path.exists(OUT + e), OUT + e
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf")
