"""Aperture gain vs measured slip (Krietsch et al., 2020, Table 1) with lines of constant dilation angle, and the permeability gain predicted
by slip x tan(psi) added to each patch's initial aperture (cubic law)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
A = pd.read_csv("data/aperture_back_calc.csv", index_col=0); MU, RG = 1.2e-3, 9810.0
SLIP = {"inj1p5": (0.2, 0.8), "inj1p2": (1.1, 1.4), "inj2p1": (0.70, 0.81), "inj1p1": (0.85, 1.1), "inj1p4": (0.6, 1.6)}   # mm, Krietsch et al. (2020) Table 1
mk = lambda z: "D" if z.startswith("S3") else "o"; L10 = np.log(10)
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.9), layout="constrained")
P = ax[0]; s = np.linspace(0, 1.8, 50)
for psi in (1, 2, 3, 5, 10):
    P.plot(s, s*np.tan(np.radians(psi))*1e3, c="0.6", lw=0.7, ls=":", zorder=1)
    xe = min(1.75, 95/(np.tan(np.radians(psi))*1e3)); P.text(xe, xe*np.tan(np.radians(psi))*1e3, f"{psi}°", fontsize=6, color="0.4", ha="left", va="bottom")
P.axhspan(0, 0, lw=0)
for iv, (lo, hi) in SLIP.items():
    r = A.loc[iv]; sb = np.hypot(r.b0_um*L10*r.se0/3, r.b1_um*L10*r.se1/3); xm = (lo + hi)/2
    P.errorbar(xm, r.db_um, xerr=[[xm - lo], [hi - xm]], yerr=sb, fmt=mk(r.zone), ms=5.5, c="C0", mec="k", mew=0.5, ecolor="C0", elinewidth=0.8, capsize=0, zorder=3)
    P.annotate(r.zone.lower(), (xm, r.db_um), xytext={"S1.0": (-14, 6), "S1.1": (5, -9)}.get(r.zone, (5, 3)), textcoords="offset points", fontsize=6, color="0.3")
r = A.loc["inj1p3"]; sb = np.hypot(r.b0_um*L10*r.se0/3, r.b1_um*L10*r.se1/3)          # HS5: shear dislocation < 0.2 mm (Krietsch et al., 2020, GRL)
P.errorbar(0.1, r.db_um, xerr=[[0.1], [0.1]], yerr=sb, fmt="D", ms=5.5, c="C0", mfc="w", mec="C0", mew=1.0, ecolor="C0", elinewidth=0.8, capsize=0, zorder=3)
P.annotate("s3.2 (slip < 0.2 mm,\nmode I dominated)", (0.2, r.db_um), xytext=(0.32, 82), fontsize=5.8, color="0.3", arrowprops=dict(arrowstyle="-", lw=0.5, color="0.5"))
P.set_xlim(0, 1.9); P.set_ylim(0, 100); P.set_xlabel("cumulative slip (mm; Krietsch et al., 2020)"); P.set_ylabel("aperture gain Δb (µm)")
P.text(0.97, 0.03, "dotted: Δb = slip × tan ψ\nopen symbol: slip upper bound", transform=P.transAxes, fontsize=6, va="bottom", ha="right", color="0.35"); P.set_title("a.", loc="left", fontweight="bold")
Q = ax[1]; b0 = np.logspace(0, np.log10(300), 200); dkm = A.dk.mean()
lk = lambda b_um: np.log10(RG*(b_um*1e-6)**3/(12*MU)) + dkm
for psi, ls in ((2, "--"), (3, "-"), (5, "-.")):
    db = 1.0*np.tan(np.radians(psi))*1e3; Q.plot(lk(b0), 3*np.log10((b0 + db)/b0), c="k", lw=1.0, ls=ls, label=f"Δb = {db:.0f} µm (≡ 1 mm slip at ψ = {psi}°)")
for iv, r in A.iterrows():
    Q.errorbar(r.logk0, r.logk1 - r.logk0, yerr=np.hypot(r.se0, r.se1), fmt=mk(r.zone), ms=5.5, c="C0", mec="k", mew=0.5, ecolor="C0", elinewidth=0.8, zorder=3)
    Q.annotate(r.zone.lower(), (r.logk0, r.logk1 - r.logk0), xytext={"S1.3": (-20, -10), "S1.2": (-16, -10)}.get(r.zone, (5, 3)), textcoords="offset points", fontsize=6, color="0.3")
Q.axhline(0, c="0.7", lw=0.6); Q.set_xlim(-17.6, -12.3); Q.set_ylim(-0.2, 3.0)
sec = Q.secondary_xaxis("top", functions=(lambda l: (12*MU*10**(np.asarray(l) - dkm)/RG)**(1/3)*1e6, lambda b: lk(np.maximum(np.asarray(b), 1e-3))))
sec.set_xticks([10, 30, 100, 300]); sec.set_xlabel("initial aperture b$_0$ (µm)", fontsize=7); sec.tick_params(labelsize=7, colors=INK2)
Q.set_xlabel("pre-stimulation log k$_0$ (m$^2$)"); Q.set_ylabel("log(k/k$_0$)"); Q.legend(fontsize=5.8, loc="upper right", frameon=False, title="added aperture, any mode", title_fontsize=5.8)
Q.set_title("b.", loc="left", fontweight="bold")
for a_ in ax:
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
Q.spines["top"].set_visible(False)
fig.savefig("figS_slip_dilation.png", dpi=250, bbox_inches="tight"); fig.savefig("figS_slip_dilation.pdf", bbox_inches="tight")
