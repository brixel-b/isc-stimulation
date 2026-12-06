import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.8, "font.family": "DejaVu Sans"})
D = pd.read_csv("/home/claude/audited/dfnhm/examples/out/concept_campaign/v9_percolation.csv"); O = ["pre", "HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
for c, n in (("pair_med", "dpair"), ("logTstar", "dT"), ("p_len", "dp")): D[n] = D[c] - D.groupby("seed")[c].transform("first")
D["dp"] *= 100; BLU = "#1f77b4"; x = np.arange(len(O))
fig, (a1, a2) = plt.subplots(2, 1, figsize=(90/25.4, 85/25.4), sharex=True, gridspec_kw=dict(hspace=0.15))
for ax, col, lab in ((a1, "dpair", "Δlog bottleneck T,\ninterval pairs (median)"), (a2, "dT", "Δlog k$_c$ (critical path,\nall intervals)")):
    q = D.groupby("state")[col].quantile([.25, .5, .75]).unstack().loc[O]
    xs = np.r_[x, x[-1] + 0.5]
    ax.fill_between(xs, np.r_[q[0.25], q[0.25].iloc[-1]], np.r_[q[0.75], q[0.75].iloc[-1]], step="post", color=BLU, alpha=0.15, lw=0)
    ax.step(xs, np.r_[q[0.5], q[0.5].iloc[-1]], where="post", c=BLU, lw=1.2); ax.plot(x, q[0.5], "D", c=BLU, ms=3)
    ax.axhline(0, c="0.75", lw=0.6, zorder=0); ax.set_ylabel(lab)
    for s in ax.spines.values(): s.set_color("#8a8a8a")
a1.set_ylim(-0.1, 1.2); a2.set_ylim(-0.1, 1.2)
p0 = D[D.state == "pre"].p_len.median(); dpe = D[D.state == "HS1"].dp.median()
a2.text(0.02, 0.95, f"p$_c$ (length fraction above k$_c$) = {p0:.4f}\np − p$_c$ after HS1 = {dpe:+.3f} percentage points", transform=a2.transAxes, va="top", fontsize=6)
a2.set_xticks(x); a2.set_xticklabels(O); a2.set_xlim(-0.3, x[-1] + 0.6)
a1.text(0.02, 0.95, "median and IQR over 24 v9 realisations (27–50)", transform=a1.transAxes, va="top", fontsize=6, color="0.35")
for a, l in ((a1, "a."), (a2, "b.")): a.text(-0.2, 1.0, l, transform=a.transAxes, fontweight="bold", fontsize=9, va="top")
fig.subplots_adjust(left=0.2, right=0.97, top=0.97, bottom=0.08)
for e in ("png", "pdf"): fig.savefig(f"/home/claude/audited/figures_out/v9_percolation_path.{e}", dpi=300)
