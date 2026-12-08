"""Figure: conductive percolation curves PRE vs POST for the 14 calibrated INV1 networks (descriptive).
Reads figures_out/perc_curves_inv1.npz -> figures_out/perc_curves_inv1.{png,pdf,svg} (new names)."""
import os, json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
FIG = "figures_out"; d = np.load(f"{FIG}/perc_curves_inv1.npz")
seeds = sorted({k.split('|')[0] for k in d.files}, key=int)
for e in ("png", "pdf", "svg"):
    assert not os.path.exists(f"{FIG}/perc_curves_inv1_1.{e}")
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
C = {"pre": "#2a6fb0", "post": "#d9771c"}; GREY = "#8a8a8a"; SOFT = "#555555"
xg = np.linspace(0, 2.2, 221)

fig, axs = plt.subplots(1, 2, figsize=(7.1, 3.5), sharey=True)
plt.subplots_adjust(left=0.08, right=0.98, top=0.86, bottom=0.3, wspace=0.08)
summary = {}
for ax, key, ttl, yl in ((axs[0], "Ptun", "a  Fracture length connected to the tunnel", "fraction connected to tunnel"),
                         (axs[1], "Fint", "b  Test intervals connected to the tunnel", None)):
    for st in ("pre", "post"):
        Y = []
        for s in seeds:
            x, y = d[f"{s}|{st}|x"], d[f"{s}|{st}|{key}"]
            ax.plot(x, y, color=C[st], lw=0.5, alpha=0.25, drawstyle="steps-post")
            Y.append(np.interp(xg, x, y))
        Y = np.array(Y); med = np.median(Y, 0)
        ax.fill_between(xg, np.percentile(Y, 25, 0), np.percentile(Y, 75, 0), color=C[st], alpha=0.15, lw=0)
        ax.plot(xg, med, color=C[st], lw=2, label={"pre": "pre-stimulation", "post": "post-stimulation"}[st])
        on = xg[np.argmax(med > 0.05)]; summary[f"{key}_{st}_onset_x"] = float(on)
        if key == "Fint":
            xs = []
            for s in seeds:
                g, x = d[f"{s}|{st}|grid"], d[f"{s}|{st}|x"]; T = float(d[f"{s}|{st}|Tstar"])
                xs.append(np.interp(-T, -g, x))
            xs = np.array(xs); summary[f"xTstar_{st}"] = [float(np.median(xs)), float(xs.min()), float(xs.max())]
            yy = 1.04 if st == "pre" else 1.09
            ax.errorbar(np.median(xs), yy, xerr=[[np.median(xs) - xs.min()], [xs.max() - np.median(xs)]],
                        fmt="v" if st == "pre" else "o", color=C[st], ms=5, lw=1, capsize=2)
    ax.axvline(1.0, color=GREY, lw=0.8, ls="--")
    ax.set_xlim(0.3, 2.1); ax.set_ylim(-0.02, 1.13)
    ax.set_title(ttl, loc="left", fontsize=8.5, fontweight="bold")
    ax.set_xlabel("p$_{eff}$/p$_c$ of fractures with T ≥ T$_c$  (lowering T$_c$ →)")
    if yl: ax.set_ylabel(yl)
    for sp in ax.spines.values(): sp.set_color(GREY); sp.set_linewidth(0.7)
    ax.tick_params(colors=SOFT, width=0.7)
axs[0].text(1.02, 0.02, "p$_c$", color=SOFT, fontsize=7)
axs[0].legend(frameon=False, loc="upper left", fontsize=7)
axs[1].text(0.35, 0.93, "markers: all intervals\njoined (T*$_{tun}$),\nmedian and range", fontsize=6.5, color=SOFT, va="top")
fig.text(0.08, 0.015, "14 INV1 networks (thin), median (bold) and interquartile band. Sweep: keep fracture segments with T ≥ T$_c$.\n"
         "p$_{eff}$ = Bour–Davy parameter of the kept in-domain fracture length, incl. the explicit fault cores (L = 80 m, p$_c$ = 6.78).\n"
         "Descriptive (PERC1-curves); geometry identical pre/post, only T changes.", fontsize=6.2, color=SOFT)
for e in ("png", "pdf", "svg"):
    fig.savefig(f"{FIG}/perc_curves_inv1_1.{e}", dpi=300)
json.dump(summary, open(f"{FIG}/perc_curves_inv1_1_figsummary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
