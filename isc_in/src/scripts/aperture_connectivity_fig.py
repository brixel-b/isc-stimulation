import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
pr = pd.read_csv("data/aperture_connectivity_links.csv"); A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); o = pd.read_csv("data/connectivity_indicators.csv")
both_src = set(o[o.phase == "pre"].source) & set(o[o.phase == "post"].source)
fig, ax = plt.subplots(1, 3, figsize=(7.48, 2.6), layout="constrained")
a = ax[0]; cols = dict(zip(sorted(pr.source.unique()), ["C0", "C1", "C2", "C4", "C5", "C6"]))
for s_, g in pr.groupby("source"):
    a.scatter(g.db_s + np.random.default_rng(1).uniform(-1.5, 1.5, len(g)), g.dlogT, s=10, c=cols[s_], alpha=0.5, lw=0)
    a.scatter(g.db_s.iloc[0], g.dlogT.mean(), s=40, c=cols[s_], edgecolor="k", lw=0.5, zorder=3); a.annotate(s_, (g.db_s.iloc[0], g.dlogT.mean()), xytext=(4, 3), textcoords="offset points", fontsize=5.6, color="0.3")
a.axhline(0, c="0.7", lw=0.6); a.axvline(0, c="0.7", lw=0.6)
a.set_xlabel("Δb at source interval (µm)"); a.set_ylabel("Δlog T of its cross-hole links")
a.text(0.03, 0.97, "links: ρ = 0.81 (n = 20)\nsource means: ρ = 0.83 (n = 6)", transform=a.transAxes, va="top", fontsize=5.8); a.set_title("a.", loc="left", fontweight="bold")
b = ax[1]; b.scatter(pr.db_min, pr.dlogS, s=14, c="0.45", lw=0); b.axhline(0, c="0.7", lw=0.6); b.axvline(0, c="0.7", lw=0.6)
b.set_xlabel("smaller Δb of the two ends (µm)"); b.set_ylabel("Δlog S of the link (path connectivity)")
b.text(0.97, 0.97, "ρ = −0.20 (p = 0.40)", transform=b.transAxes, va="top", ha="right", fontsize=5.8); b.set_title("b.", loc="left", fontweight="bold")
c = ax[2]; L = o.drop_duplicates(["source", "obs"])[["source", "obs", "status"]]; L = L[L.source.isin(A.index) & L.obs.isin(A.index) & L.source.isin(both_src)].copy()
L["db_obs"] = A.loc[L.obs, "db_um"].values; rng = np.random.default_rng(2)
for i, (st, lab) in enumerate((("both", "existing"), ("new", "new"), ("lost", "lost"))):
    d = L[L.status == st]; c.scatter(i + rng.uniform(-0.12, 0.12, len(d)), d.db_obs, s=14, c=["0.55", "C0", "C3"][i], lw=0); c.plot([i - 0.25, i + 0.25], [d.db_obs.median()]*2, c="k", lw=1.8)
    c.text(i, -55, f"n = {len(d)}", ha="center", fontsize=5.8, color="0.4")
c.axhline(0, c="0.7", lw=0.6); c.set_xticks([0, 1, 2], ["existing", "new", "lost"]); c.set_ylim(-62, 145); c.set_ylabel("Δb at receiver interval (µm)")
c.text(0.03, 0.97, "new vs existing: p = 0.08", transform=c.transAxes, va="top", fontsize=5.8); c.set_title("c.", loc="left", fontweight="bold")
for a_ in ax:
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
fig.savefig("figS_aperture_connectivity.png", dpi=250, bbox_inches="tight")
