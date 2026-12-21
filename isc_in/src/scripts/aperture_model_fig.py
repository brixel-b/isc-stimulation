import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
D = pd.read_csv("data/aperture_back_calc.csv", index_col=0); p = pd.read_csv("data/aperture_model_params.csv", index_col=0).iloc[:, 0]
MU, RG = 1.2e-3, 9810.0; dkm = D.dk.mean()
lk = lambda b_um: np.log10(RG*(b_um*1e-6)**3/(12*MU)) + dkm; bk = lambda logk: (12*MU*10**(logk - dkm)/RG)**(1/3)*1e6
mk = lambda z: "D" if z.startswith("S3") else "o"
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.9), layout="constrained")
A = ax[0]; x = np.linspace(0, 100, 50)
A.plot(x, x, c="0.5", lw=0.8); A.text(30, 23, "1:1", fontsize=6.5, color="0.4", rotation=33)
A.plot(x, x + p.db_um, c="k", lw=1.2, label=f"constant added aperture, Δb = {p.db_um:.0f} ± {p.db_se:.0f} µm")
A.plot(x, p.a_um + p.c*x, c="C0", lw=1.2, ls="--", label=f"b$_1$ = {p.a_um:.0f} µm + {p.c:.2f} b$_0$")
xp = np.linspace(1, 100, 200); A.plot(xp, bk(p.pl_int + (1 + p.pl_slope)*lk(xp)), c="C0", lw=1.2,
       label=f"power law from k fit: b$_1$ ∝ b$_0^{{{1 + p.pl_slope:.2f}}}$")
for iv, r in D.iterrows():
    A.scatter(r.b0_um, r.b1_um, marker=mk(r.zone), s=34, c="C0", edgecolor="k", lw=0.5, zorder=3)
    A.annotate(r.zone.lower(), (r.b0_um, r.b1_um), xytext={"S1.0": (-4, 7), "S1.1": (5, -8)}.get(r.zone, (5, -3)), textcoords="offset points", fontsize=6, color="0.3")
A.set_xlim(0, 100); A.set_ylim(0, 175); A.set_xlabel("pre-stimulation aperture b$_0$ (µm)"); A.set_ylabel("post-stimulation aperture b$_1$ (µm)")
A.legend(fontsize=6, loc="upper left", frameon=False); A.set_title("a.", loc="left", fontweight="bold")
m = 1 + p.pl_slope; C = bk(p.pl_int + m*lk(1.0)); bstar = C**(1/(1 - m))
I = A.inset_axes([0.60, 0.07, 0.38, 0.36]); xi = np.linspace(1, 600, 300)
I.plot(xi, xi, c="0.5", lw=0.7); I.plot(xi, xi + p.db_um, c="k", lw=0.9); I.plot(xi, p.a_um + p.c*xi, c="C0", lw=0.9, ls="--"); I.plot(xi, C*xi**m, c="C0", lw=0.9)
I.axvspan(0, D.b0_um.max(), color="0.92", lw=0, zorder=0)
for iv, r in D.iterrows(): I.scatter(r.b0_um, r.b1_um, marker=mk(r.zone), s=8, c="C0", edgecolor="k", lw=0.3, zorder=3)
I.scatter([bstar], [bstar], marker="*", s=45, c="k", zorder=4); I.annotate(f"{bstar:.0f} µm\n(log k* = {lk(bstar):.1f})", (bstar, bstar), xytext=(bstar + 30, bstar - 190), fontsize=5, ha="left",
    arrowprops=dict(arrowstyle="-", lw=0.5, color="k"))
I.set_xlim(0, 600); I.set_ylim(0, 600); I.tick_params(labelsize=5, length=2, width=0.5); I.set_xticks([0, 200, 400, 600]); I.set_yticks([0, 200, 400, 600])
for sp in I.spines.values(): sp.set_linewidth(0.5)
I.text(D.b0_um.max() + 8, 560, "← data range", fontsize=5, ha="left", va="center", color="0.4")
B = ax[1]; k0 = np.linspace(-17.6, -12.3, 200)
B.plot(k0, p.pl_int + p.pl_slope*k0, c="C0", lw=1.2, label="power law in k (2 parameters)")
B.plot(k0, lk(bk(k0) + p.db_um) - k0, c="k", lw=1.2, label=f"cubic law + constant Δb (1 parameter)")
B.plot(k0, lk(p.a_um + p.c*bk(k0)) - k0, c="C0", lw=1.0, ls="--", label="cubic law + linear Δb (2 parameters)")
for iv, r in D.iterrows():
    B.errorbar(r.logk0, r.logk1 - r.logk0, yerr=np.hypot(r.se0, r.se1), fmt=mk(r.zone), ms=5.5, c="C0", mec="k", mew=0.5, ecolor="C0", elinewidth=0.8, zorder=3)
    B.annotate(r.zone.lower(), (r.logk0, r.logk1 - r.logk0), xytext={"S1.3": (-22, -10), "S1.2": (-18, -10), "S3.1": (4, 5)}.get(r.zone, (5, 3)), textcoords="offset points", fontsize=6, color="0.3")
B.axhline(0, c="0.7", lw=0.6); B.set_xlim(-17.6, -12.3); B.set_ylim(-0.6, 3.0)
B.set_xlabel("pre-stimulation log k$_0$ (m$^2$)"); B.set_ylabel("log(k/k$_0$)"); B.legend(fontsize=6, loc="upper right", frameon=False)
B.text(0.03, 0.03, "rms of log k$_1$: 0.16 (constant Δb),\n0.10 (linear Δb), 0.10 (power law)", transform=B.transAxes, fontsize=5.8, color="0.3", va="bottom")
B.set_title("b.", loc="left", fontweight="bold")
for a_ in ax:
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
fig.savefig("figS_aperture_model.png", dpi=250, bbox_inches="tight"); fig.savefig("figS_aperture_model.pdf", bbox_inches="tight")
print("zero-gain for constant db: none (log k/k0 -> 0 only as k0 -> inf); gain at log k0 = -12.5:", round(float(lk(bk(-12.5) + p.db_um) + 12.5), 2))
