"""Injection pressure, flow and located seismicity for the six HS stimulations (inj_parameter_7_3.mat, reassembled; GTS-viewer catalogue)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.dates as md
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans"})
cat = pd.read_csv("data/seismic_catalogue_viewer.csv"); M = pd.read_csv("data/hs_injection_metrics.csv", index_col=0)
order = ["HS8", "HS3", "HS1", "HS2", "HS5", "HS4"]
fig, ax = plt.subplots(3, 2, figsize=(7.48, 6.6), layout="constrained", sharey=False); ax = ax.T.ravel()
for A, hs in zip(ax, order):
    d = pd.read_csv(f"data/hs_series/{hs}_injection.csv", parse_dates=["time_utc"]); c = cat[cat.hs == hs].copy(); c["t"] = pd.to_datetime(c.time_utc)
    A.plot(d.time_utc, d.p_MPa, c="k", lw=0.8, zorder=3); A.set_ylim(0, 12); A.set_ylabel("pressure (MPa)")
    B = A.twinx(); B.fill_between(d.time_utc, 0, d.flow_Lmin.clip(lower=0), color="C0", alpha=0.25, lw=0); B.set_ylim(0, 75); B.set_ylabel("flow (L/min)", color="C0"); B.tick_params(axis="y", colors="C0")
    C = A.twinx(); C.spines["right"].set_visible(False); C.set_yticks([]); C.set_ylim(-6.5, -1.5)
    C.scatter(c.t, c.MA, s=2, c="C3", lw=0, alpha=0.6, zorder=2)
    r = M.loc[hs]
    A.set_title(f"{hs} · {r.zone} · log k$_0$ {r.logk0:.1f} · Δlog k {r.dlogk:.2f}", loc="left", fontsize=7.5, fontweight="bold")
    A.text(0.99, 0.97, f"N = {len(c)}   p at events (median) {r.P_events_median:.1f} MPa\ninjectivity ×{r.II_ratio:.1f} (first → last cycle)", transform=A.transAxes, ha="right", va="top", fontsize=6.3,
           bbox=dict(fc="w", ec="none", alpha=0.8, pad=1))
    A.xaxis.set_major_formatter(md.DateFormatter("%H:%M")); A.set_zorder(B.get_zorder() + 2); A.patch.set_visible(False)
h = [plt.Line2D([], [], c="k", lw=0.8), plt.Rectangle((0, 0), 1, 1, fc="C0", alpha=0.25), plt.Line2D([], [], marker="o", ls="", ms=3, c="C3")]
fig.legend(h, ["injection pressure", "injection flow", "located events (M$_A$, scale −6.5 to −1.5, not shown)"], loc="outside lower center", ncol=3, fontsize=7, frameon=False)
fig.text(0.0, 1.0, "left column: S1 faults; right column: S3 faults and S1.2", fontsize=6.5, color="0.4", va="bottom")
fig.savefig("figS_hs_pressure_seismicity.png", dpi=250, bbox_inches="tight")
