"""fig_field_model_netrise_v2 (31 Dec 2026, DESCRIPTIVE; v1 with the x10 line labels moved off the lines): supplementary scatter of field vs model largest net rise per monitoring interval
and stimulation (verify_transient_v1, state after each step), to show the field-model difference that panel d's rank correlation hides."""
import numpy as np, pandas as pd, sys, pathlib, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R = str(pathlib.Path(__file__).resolve().parents[4]); sys.path[:0] = [R, R + "/dfnhm/examples/field_analysis"]; import isc_style as ST
d = pd.read_csv(R + "/dfnhm/examples/out/verify_transient_v1/per_interval.csv", encoding="utf-8"); a = d[d.state == "after"]
g = a.groupby(["hs", "obs"]).agg(field=("field_max_netrise_kPa", "first"), mmed=("model_max_netrise_kPa", "median"), mlo=("model_max_netrise_kPa", "min"), mhi=("model_max_netrise_kPa", "max")).reset_index()
FL = 1.0; ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; COL = {h: (ST.HSC[h] if h != "HS1" else "#c46a9b") for h in ORDER}
MK = {"prp1": "o", "prp2": "s", "prp3": "^"}
ST.apply(); WF, HF = 89, 66; fig = ST.figure(WF, HF); ax = ST.axes(fig, 13, 11, 46, 50)
ax.set_xscale("log"); ax.set_yscale("log"); L = (0.6, 2e4); ax.set_xlim(*L); ax.set_ylim(*L)
xx = np.array(L); ax.plot(xx, xx, color="#444444", lw=0.7, zorder=1)
for k in (10, 0.1): ax.plot(xx, xx * k, color="#9a9a9a", lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.text(2.2, 9, "model \u00d710", fontsize=5.0, color=ST.INK2, ha="left", va="center")
ax.text(2.5e3, 110, "model \u00f710", fontsize=5.0, color=ST.INK2, ha="center", va="top")
ax.axvline(FL, color="#cccccc", lw=0.5, zorder=0)
for _, r in g.iterrows():
    x = max(r.field, FL); lo, hi = max(r.mlo, FL), max(r.mhi, FL); c = COL[r.hs]; floor = r.field <= FL
    ax.plot([x, x], [lo, hi], color=c, lw=0.6, alpha=0.7, zorder=2)
    ax.plot([x], [r.mmed], ls="none", marker=MK[r.obs[:4]], ms=3.4, mfc="white" if floor else c, mec=c, mew=0.8, zorder=3)
ax.set_xticks([1, 10, 100, 1e3, 1e4]); ax.set_xticklabels(["\u2264 1", "10", "100", "1k", "10k"]); ax.set_yticks([1, 10, 100, 1e3, 1e4]); ax.set_yticklabels(["1", "10", "100", "1k", "10k"])
ax.minorticks_off(); ax.set_xlabel("field largest net rise (kPa)", fontsize=6.6); ax.set_ylabel("model largest net rise (kPa)", fontsize=6.6)
LK = dict(loc="upper left", fontsize=5.4, frameon=False, handlelength=1.0, handletextpad=0.5, borderaxespad=0, borderpad=0, labelspacing=0.45)
fig.legend([Line2D([], [], ls="none", marker="o", ms=3.4, color=COL[h]) for h in ORDER], ORDER, bbox_to_anchor=(62 / WF, 61 / HF), **LK)
fig.legend([Line2D([], [], ls="none", marker=MK[b], ms=3.4, mfc="white", mec="#333333") for b in MK], ["PRP1-x", "PRP2-x", "PRP3-x"], bbox_to_anchor=(62 / WF, 33 / HF), **LK)
fig.text(62 / WF, 19 / HF, "bar: range of\n4 networks\nopen: field \u2264 1 kPa", fontsize=5.4, color=ST.INK2, va="top", linespacing=1.25)
# Shows: Field vs model largest net rise: log-log scatter, one point per monitoring interval and stimulation (42), model median over 4 networks with range bars, colour = stimulation, shape = borehole. Model/field median ratio 3.7; 16 of 38 within x3; Spearman 0.57.
# Changed: labels of the dotted x10 lines moved beside the lines.
# Methods:
# 1. verify_transient_v1 per_interval.csv, state after each step: largest net rise over the injection periods (screen v4 rule) at the 7 model monitoring intervals.
# 2. Model: 1 mL/min unit response superposed over the measured flow; median and range over networks 27, 199, 218, 247.
# 3. Field values at or below 1 kPa (4 of 42, including small drops) drawn as open markers at 1 kPa; model ranges reaching 0 drawn to 1 kPa.
# 4. Lines: 1:1 (solid), model 10 times higher or lower (dotted).
ST.save(fig, "fig_field_model_netrise_v2")
import shutil; shutil.copy("fig_field_model_netrise_v2.png", R + "/figures_out/paper/fig_field_model_netrise_v2.png")
