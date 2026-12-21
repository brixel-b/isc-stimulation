import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
k = pd.read_csv("data/cri_paired_D.csv").dropna(subset=["T0", "T1"])
dT, dS = np.log10(k.T1/k.T0), np.log10(k.S1/k.S0)
fig, ax = plt.subplots(figsize=(2.6, 3.2), constrained_layout=True)
lim = (-1.3, 0.9)
for c in [0, 0.5, 1.0, 1.5]:
    xx = np.array([-1.3, 1.3]); ax.plot(xx, xx + c, c="#d0d0d0", lw=.7, zorder=1)
    xl = max(-1.27, -0.97 - c)
    ax.text(xl, xl + c + 0.02, "Δlog D = 0" if c == 0 else f"{c:+.1f}", fontsize=5.5, color="0.55", rotation=45, va="bottom", rotation_mode="anchor")
ax.axhline(0, c="0.3", lw=.7); ax.axvline(0, c="0.3", lw=.7)
U = pd.read_csv("data/cri_fit_uncertainty.csv")
u = U.pivot_table(index=["source","obs"], columns="phase", values=["sT","sS"])
C = np.load("data/repeat_cov_ST.npy"); RS, RT = np.sqrt(C[0,0]), np.sqrt(C[1,1])
def err(g, q, R):
    key = list(zip(g.source, g.obs))
    return 2*np.sqrt(np.array([u.loc[kk, (q,"pre")]**2 + u.loc[kk, (q,"post")]**2 for kk in key]) + R**2)
cols = {"inj1p1": "#257de0", "inj1p4": "#7fb2ee", "inj2p4": "#f47230"}
for src, g in k.groupby("source"):
    c = cols.get(src, "#9a9a9a"); lab = {"inj1p1": "from S1.2 (stim.)", "inj1p4": "from S3.1 (stim.)", "inj2p4": "from S3"}.get(src)
    xs, ys = np.log10(g.S1/g.S0), np.log10(g.T1/g.T0)
    ax.errorbar(xs, ys, xerr=err(g, "sS", RS), yerr=err(g, "sT", RT), fmt="none", ecolor=c, elinewidth=.6, alpha=.6, capsize=0, zorder=2)
    mk = "D" if src in ("inj1p1", "inj1p4") else "o"
    ax.scatter(xs, ys, s=32 if mk == "o" else 26, marker=mk, c=c, edgecolor="white", lw=.6, zorder=3, label=lab)
ax.scatter([], [], s=32, c="#9a9a9a", edgecolor="white", lw=.6, label="other faults")
ax.errorbar(dS.mean(), dT.mean(), xerr=2*dS.std(ddof=1)/np.sqrt(len(dS)), yerr=2*dT.std(ddof=1)/np.sqrt(len(dT)), elinewidth=1.1, capsize=2, fmt="s", ms=7, c="k", mec="white", mew=.8, zorder=5, label="mean ± 2 s.e.")
ax.set(xlim=lim, ylim=(-1.0, 1.3), xlabel=r"log($S/S_0$)", ylabel=r"log($T/T_0$)")
ax.errorbar([], [], xerr=[], yerr=[], fmt="none", ecolor="0.4", elinewidth=.6, label="±2σ")
leg = ax.legend(fontsize=6, loc="lower right", frameon=True, framealpha=1, edgecolor="0.8", markerscale=0.7, handletextpad=0.3, borderpad=0.35, labelspacing=0.3, handlelength=1.2, fancybox=False)
for h in leg.legend_handles:
    if hasattr(h, "set_sizes"): h.set_sizes([20])
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.grid(True, lw=0.4, color="#e6e6e6"); ax.set_axisbelow(True); ax.set_box_aspect(1.12)
fig.savefig("figS_cri_T_S_split.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig("figS_cri_T_S_split.pdf", bbox_inches="tight", pad_inches=0.03)
print(dS.min(), dS.max(), dT.min(), dT.max())
