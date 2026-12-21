import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
D = pd.read_csv("data/series_model_fit.csv", index_col=0); A_ = pd.read_csv("data/aperture_back_calc.csv", index_col=0); p = pd.read_csv("data/aperture_model_params.csv", index_col=0).iloc[:, 0]
MU, RG = 1.2e-3, 9810.0; dkv = A_.loc[D.index, "dk"].values
lk_add = np.log10(RG*((A_.loc[D.index, "b0_um"].values + p.db_um)*1e-6)**3/(12*MU)) + dkv
lk_pl = D.logk0 + p.pl_int + p.pl_slope*D.logk0
mk = lambda z: "D" if z.startswith("S3") else "o"
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.9), layout="constrained")
A = ax[0]; x = np.array([-15.6, -12.8]); A.plot(x, x, c="0.5", lw=0.8)
for lab, pred, c, m in (("power law in k (rms 0.10)", lk_pl, "C0", "o"), ("additive aperture, 46 µm (rms 0.16)", lk_add, "k", "s"), ("series: near field ×10$^{1.95}$, network ceiling (rms 0.25)", D.lk1_series, "C3", "^")):
    A.scatter(D.logk1, pred, marker=m, s=18, facecolor="none", edgecolor=c, lw=0.9, label=lab)
A.set_xlim(*x); A.set_ylim(*x); A.set_xlabel("observed log k$_1$ (m$^2$)"); A.set_ylabel("predicted log k$_1$ (m$^2$)"); A.legend(fontsize=5.6, loc="upper left", frameon=False)
A.set_title("a.", loc="left", fontweight="bold")
B = ax[1]
for iv, r in D.iterrows():
    B.annotate("", xy=(r.lk_net, r.logk1), xytext=(r.lk_net, r.logk0), arrowprops=dict(arrowstyle="-|>", color="C0", lw=0.9, mutation_scale=7))
    B.scatter(r.lk_net, r.logk1, marker=mk(r.zone), s=30, c="C0", edgecolor="k", lw=0.5, zorder=3); B.scatter(r.lk_net, r.logk0, marker=mk(r.zone), s=22, facecolor="w", edgecolor="C0", lw=0.9, zorder=3)
    B.annotate(r.zone.lower(), (r.lk_net, r.logk1), xytext=(5, 2), textcoords="offset points", fontsize=6, color="0.3")
x = np.array([-14.3, -12.9]); B.plot(x, x, c="0.5", lw=0.8); B.text(-13.05, -12.75, "pulse = network", fontsize=5.8, color="0.4", ha="right")
B.set_xlim(*x); B.set_ylim(-17.5, -12.6); B.set_xlabel("network log k (cross-hole, m$^2$)"); B.set_ylabel("pulse-test log k (m$^2$)")
B.text(0.03, 0.03, "open: before   filled: after", transform=B.transAxes, fontsize=6, color="0.3"); B.set_title("b.", loc="left", fontweight="bold")
for a_ in ax:
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
fig.savefig("figS_series_model.png", dpi=250, bbox_inches="tight")
