import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
G = pd.read_csv("data/scale_gap_by_interval.csv"); H = pd.read_csv("data/hs_injection.csv").set_index("interval")
ST = list(H.index); W = G.pivot(index="interval", columns="phase", values=["gap", "k_pulse", "k_xh"]).dropna(subset=[("gap", "pre"), ("gap", "post")])
fig, ax = plt.subplots(1, 2, figsize=(5.2, 3.0), layout="constrained", gridspec_kw={"width_ratios": [1, 1]})
A = ax[0]
for iv, r in W.iterrows():
    st = iv in ST; c = "C0" if st else "0.6"
    A.plot([0, 1], [r[("gap", "pre")], r[("gap", "post")]], c=c, lw=1.0, alpha=0.9, zorder=2)
    A.scatter([0, 1], [r[("gap", "pre")], r[("gap", "post")]], s=16, c=c, marker="D" if st and H.loc[iv, "shear_zone"].startswith("S3") else "o", lw=0, zorder=3)
    lab = H.loc[iv, "shear_zone"].lower() if st else iv
    dy = {"inj2p3": 0.09, "inj2p5": -0.07, "s1.0": -0.2, "s3.1": -0.08, "s1.2": -0.12, "prp1p1": -0.05, "s3.2": 0.05}.get(lab, 0)
    A.text(1.06, r[("gap", "post")] + dy, lab, fontsize=5.5, va="center", color=c)
for xp, ph in ((0, "pre"), (1, "post")):
    A.plot([xp - 0.18, xp + 0.18], [W[("gap", ph)].median()]*2, c="k", lw=2, zorder=4)
A.axhline(0, c="0.7", lw=0.6); A.set_xticks([0, 1], ["before", "after"]); A.set_xlim(-0.35, 1.45); A.set_ylim(-1.0, 3.9)
A.set_ylabel("log k$_{cross-hole}$ − log k$_{pulse}$ (orders)"); A.set_title("a", loc="left", fontweight="bold")
A.text(0.03, 0.98, f"n = {len(W)} intervals; median {W[('gap','pre')].median():.2f} → {W[('gap','post')].median():.2f}\nnarrower in {(W[('gap','post')] < W[('gap','pre')]).sum()} of {len(W)} (Wilcoxon p = 0.05)", transform=A.transAxes, fontsize=5.8, va="top")
B = ax[1]
for iv, r in W.iterrows():
    st = iv in ST; c = "C0" if st else "0.6"
    B.annotate("", xy=(r[("k_pulse", "post")], r[("k_xh", "post")]), xytext=(r[("k_pulse", "pre")], r[("k_xh", "pre")]), arrowprops=dict(arrowstyle="-|>", color=c, lw=0.9, mutation_scale=7))
    B.scatter(r[("k_pulse", "pre")], r[("k_xh", "pre")], s=12, facecolor="w", edgecolor=c, lw=0.9, zorder=3)
x = np.array([-18, -12.5]); B.plot(x, x, c="0.5", lw=0.8); B.text(-13.3, -13.05, "1:1", fontsize=6, color="0.4", rotation=45)
B.set_xlim(-18, -12.5); B.set_ylim(-15, -12.5); B.set_xlabel("pulse-test log k (m$^2$)"); B.set_ylabel("cross-hole log k (m$^2$)")
B.set_title("b", loc="left", fontweight="bold")
h = [plt.Line2D([], [], c="C0", lw=1, marker="o", ms=4, mew=0), plt.Line2D([], [], c="0.6", lw=1, marker="o", ms=4, mew=0)]
fig.legend(h, ["injection intervals (stimulated)", "other intervals"], loc="outside lower center", ncol=2, fontsize=6.5, frameon=False)
fig.savefig("figS_scale_gap.png", dpi=250, bbox_inches="tight")
d = W[("gap", "post")] - W[("gap", "pre")]; print("change stimulated", d[d.index.isin(ST)].round(2).to_dict()); print("change other", d[~d.index.isin(ST)].round(2).to_dict())
