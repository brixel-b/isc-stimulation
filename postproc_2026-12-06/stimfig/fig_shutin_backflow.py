import sys, glob, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
SRC, CSV, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
SPC, INK2 = "#8a8a8a", "#6b6b6b"; plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.8, "axes.edgecolor": SPC})
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; C = {"HS2": "#de77ae", "HS4": "#8073ac", "HS5": "#542788", "HS3": "#c51b7d", "HS8": "#8e0152", "HS1": "#f1b6da"}
R = pd.read_csv(CSV).set_index("hs").loc[ORDER]
fig, ax = plt.subplots(1, 2, figsize=(120/25.4, 55/25.4), gridspec_kw=dict(wspace=0.5)); fig.subplots_adjust(left=0.1, right=0.98, top=0.88, bottom=0.2)
a = ax[0]; a.bar(range(6), 100*R.f_inj, color=[C[h] for h in ORDER], width=0.6)
for i, h in enumerate(ORDER): a.text(i, 100*R.f_inj[h] + 0.8, f"{R.V_vent_L[h]:.0f} L", ha="center", fontsize=5.5, color=INK2)
a.set_xticks(range(6)); a.set_xticklabels(ORDER); a.set_ylabel("vented / injected volume (%)")
a = ax[1]   # each venting: pressure just before venting vs volume vented in the following 10 min (descriptive, not pre-registered)
for hs in ORDER:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0]); q = d.cleaned_flow_lpm.values; p = d.Injection_Pressure_MPa.values
    st = np.where((q[1:] < -0.5) & (q[:-1] >= -0.5))[0] + 1; ev = []
    for i in st:
        if not ev or i - ev[-1] > 120: ev.append(i)
    for i in ev:
        w = slice(i, min(i + 600, len(q))); v = np.nansum(np.where(q[w] < -0.5, -q[w], 0))/60; a.scatter(max(p[i - 5], 0.05), max(v, 0.1), s=14, c=C[hs], edgecolor="k" if hs == "HS8" else "white", lw=0.5, zorder=3)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("interval pressure at venting (MPa)"); a.set_ylabel("vented volume, next 10 min (L)")
a.legend([plt.Line2D([], [], ls="", marker="o", mfc=C[h], mec="k" if h == "HS8" else "white", ms=4) for h in ORDER], ORDER, fontsize=5.5, frameon=False, ncol=2, loc="upper left", handletextpad=0.1)
for a, l in zip(ax, "ab"):
    a.text(-0.28, 1.04, l + ".", transform=a.transAxes, fontweight="bold", fontsize=9, va="bottom")
    for k in ("top", "right"): a.spines[k].set_visible(False)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf")
