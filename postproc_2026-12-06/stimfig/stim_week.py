import sys, glob, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.dates as mdates
from datetime import datetime, timedelta
SRC = sys.argv[1]; OUT = sys.argv[2]; MODE = sys.argv[3]   # calendar | compressed
plt.rcParams.update({"font.size": 7.5, "axes.linewidth": 1.0, "font.family": "DejaVu Sans"})
def dn(x): return np.array([datetime.fromordinal(int(v)) + timedelta(days=v % 1) - timedelta(days=366) for v in x])
recs = []
for f in glob.glob(f"{SRC}/*/*/Injection_protocol/*.dat"):
    d = pd.read_csv(f); n = f.split("/")[-4]
    d = d.iloc[::5]                                    # 1 s -> 5 s for plotting
    t = d.time_datenum.values; q = d.cleaned_flow_lpm.values; p = d.Injection_Pressure_MPa.values
    recs.append((t[0], n, t, q, p))
recs.sort()
V0 = 0.0; fig, ax2 = plt.subplots(2, 1, figsize=(180/25.4, 1.95), sharex=True)
ax = [ax2[0], ax2[1], ax2[0].twinx()]
INK = "#222"; COLS = ["#1f4e9c", "#c0392b", "#2e7d32"]
gap = 0.07  # days between tests in compressed mode
x0 = 0.0; xt, xl, bounds, breaks = [], [], [], []
for t0, n, t, q, p in recs:
    dtd = np.diff(t, prepend=t[0])
    V = V0 + np.cumsum(np.clip(q, 0, None) * dtd * 1440) / 1000.0   # m3
    x = dn(t) if MODE == "calendar" else x0 + (t - t[0])
    ax[0].plot(x, q, c=COLS[0], lw=0.6); ax[1].plot(x, p, c=COLS[1], lw=0.6); ax[2].plot(x, V, c=COLS[2], lw=1.4)
    xm = x[len(x)//2]
    ax[0].text(xm, 1.03, n, ha="center", va="bottom", fontsize=7.5, fontweight="bold", transform=ax[0].get_xaxis_transform())
    if MODE == "compressed":
        xt.append(xm); xl.append(dn([t0])[0].strftime("%d Feb")); bounds.append((x[0], x[-1]))
        if x0 > 0: breaks.append(x0 - gap/2)
        x0 = x[-1] + gap
    V0 = V[-1]
ax[1].set_ylabel("pressure\n(MPa)", color=COLS[1]); ax[1].tick_params(axis="y", colors=COLS[1])
ax[0].set_ylim(-1, 38); ax[1].set_ylim(-0.3, 12); ax[2].set_ylim(0, 10); ax[2].set_yticks([0, 4, 8]); ax[0].set_yticks([0, 15, 30]); ax[1].set_yticks([0, 5, 10])
for a in ax:
    for sp in a.spines.values(): sp.set_color("#4a4a4a")
    a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
ax[2].spines["left"].set_visible(False); ax[2].spines["bottom"].set_visible(False)
import matplotlib.transforms as mtr
from matplotlib.patches import Rectangle
for a in (ax[0], ax[1]):
    tr = mtr.blended_transform_factory(a.transData, a.transAxes)
    for xb in breaks:
        w = gap * 0.45
        a.add_patch(Rectangle((xb - w/2, -0.03), w, 0.06, transform=tr, fc="white", ec="none", clip_on=False, zorder=10))
        for dx in (-w/2, w/2):
            a.plot([xb + dx - 0.012, xb + dx + 0.012], [-0.045, 0.045], transform=tr, c="#4a4a4a", lw=0.9, clip_on=False, zorder=11)
ax[0].set_ylabel("flow rate\n(L/min)", color=COLS[0]); ax[0].tick_params(axis="y", colors=COLS[0])
ax[2].set_ylabel("cum. volume\n(m³)", color=COLS[2]); ax[2].tick_params(axis="y", colors=COLS[2])
if MODE == "calendar":
    ax[1].xaxis.set_major_locator(mdates.DayLocator()); ax[1].xaxis.set_major_formatter(mdates.DateFormatter("%d Feb"))
    ax[1].set_xlim(datetime(2017, 2, 8), datetime(2017, 2, 16)); ax[1].set_xlabel("date (2017)")
else:
    ax[1].set_xticks(xt); ax[1].set_xticklabels(xl); ax[1].set_xlim(-0.05, x0 - gap + 0.05)
    ax[1].set_xlabel("stimulation date (2017); time between stimulations (overnight, weekend) cut at //")
ax[2].text(0.008, 0.95, f"total injected {V0:.1f} m³", transform=ax[2].transAxes, ha="left", va="top", fontsize=7, color=COLS[2])
fig.align_ylabels(ax2); fig.tight_layout(h_pad=0.3)
fig.savefig(OUT + ".png", dpi=300); fig.savefig(OUT + ".pdf")
print("total", V0)
