import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
m = pd.read_csv("data/pressure_transfer_ratio_pairs.csv"); b = m[m.status == "both"]
cols = {"inj1p1": "#257de0", "inj1p4": "#7fb2ee", "inj2p4": "#f47230"}
labs = {"inj1p1": "from S1.2 (stim.)", "inj1p4": "from S3.1 (stim.)", "inj2p4": "from S3"}
fig, (A, B) = plt.subplots(1, 2, figsize=(5.2, 3.2), constrained_layout=True)
lim = (-2.4, 0.2)
A.plot(lim, lim, c="0.3", lw=.8)
for src, g in b.groupby("source"):
    mk = "D" if src in ("inj1p1", "inj1p4") else "o"
    A.scatter(np.log10(g.ratio_pre), np.log10(g.ratio_post), s=32 if mk == "o" else 26, marker=mk, c=cols.get(src, "#9a9a9a"), edgecolor="white", lw=.6, zorder=3, label=labs.get(src))
A.scatter([], [], s=32, c="#9a9a9a", edgecolor="white", lw=.6, label="other faults")
A.set(xlim=lim, ylim=lim, xlabel=r"log($\Delta p_{obs}/\Delta p_{src}$), pre", ylabel=r"log($\Delta p_{obs}/\Delta p_{src}$), post")
A.text(-0.25, -0.38, "1:1", fontsize=6.5, color=INK2, rotation=45)
A.legend(fontsize=6, loc="lower right", frameon=True, fancybox=False, framealpha=1, edgecolor="0.8", handletextpad=0.3, borderpad=0.35, labelspacing=0.3)
k = b.dropna(subset=["dlog_obs_perQ"]); lim2 = (-1.25, 0.75)
for c in [-0.5, 0, 0.5, 1.0, 1.5]:
    xx = np.array([-1.5, 1.0]); B.plot(xx, xx + c, c="#d0d0d0", lw=.7, zorder=1)   # y - x = dlog ratio? (obs - src)
B.axhline(0, c="0.3", lw=.7); B.axvline(0, c="0.3", lw=.7)
for src, g in k.groupby("source"):
    mk = "D" if src in ("inj1p1", "inj1p4") else "o"
    B.scatter(g.dlog_src_perQ, g.dlog_obs_perQ, s=32 if mk == "o" else 26, marker=mk, c=cols.get(src, "#9a9a9a"), edgecolor="white", lw=.6, zorder=3)
B.errorbar(k.dlog_src_perQ.mean(), k.dlog_obs_perQ.mean(), xerr=2*k.dlog_src_perQ.std()/np.sqrt(len(k)), yerr=2*k.dlog_obs_perQ.std()/np.sqrt(len(k)),
           fmt="s", ms=7, c="k", mec="white", mew=.8, capsize=2, elinewidth=1.1, zorder=5)
for c in [0, 0.5, 1.0]:
    xl = max(-1.22, -1.0 - c); B.text(xl, xl + c + 0.02, "Δ ratio = 0" if c == 0 else f"{c:+.1f}", fontsize=5.5, color="0.55", rotation=45, va="bottom", rotation_mode="anchor")
B.set(xlim=lim2, ylim=(-1.0, 1.0), xlabel=r"log change, source $\Delta p/Q$", ylabel=r"log change, receiver $\Delta p/Q$")
for ax, l in zip((A, B), "ab"):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.grid(True, lw=0.4, color="#e6e6e6"); ax.set_axisbelow(True); ax.set_box_aspect(1.12)
    ax.annotate(l + ".", xy=(0, 1), xycoords="axes fraction", xytext=(-34, 4), textcoords="offset points", fontweight="bold", fontsize=9, va="bottom")
fig.savefig("figS_transfer_ratio.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig("figS_transfer_ratio.pdf", bbox_inches="tight", pad_inches=0.03)
print(np.log10(b.ratio_pre).min(), np.log10(b.ratio_post).max(), k.dlog_obs_perQ.min(), k.dlog_obs_perQ.max(), k.dlog_src_perQ.min(), k.dlog_src_perQ.max())
