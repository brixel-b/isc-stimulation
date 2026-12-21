import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
S = pd.read_csv("data/own_slip_prediction.csv", index_col=0); K = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); H = pd.read_csv("data/hs_injection.csv").set_index("interval")
mk = lambda z: "D" if z.startswith("S3") else "o"
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.9), layout="constrained", gridspec_kw={"width_ratios": [1, 0.8]})
A = ax[0]; x = np.array([-15.6, -12.8]); A.plot(x, x, c="0.5", lw=0.8)
for iv, r in S.iterrows():
    A.plot([r.logk1, r.logk1], [r.pred_uniform, r.pred_own], c="0.75", lw=0.7, zorder=1)
    A.scatter(r.logk1, r.pred_uniform, marker=mk(r.zone), s=30, c="C0", edgecolor="k", lw=0.5, zorder=3)
    A.scatter(r.logk1, r.pred_own, marker=mk(r.zone), s=30, facecolor="w", edgecolor="C3", lw=1.0, zorder=3)
    A.annotate(r.zone.lower(), (r.logk1, r.pred_uniform), xytext=(5, -3), textcoords="offset points", fontsize=6, color="0.3")
A.set_xlim(*x); A.set_ylim(*x); A.set_xlabel("observed log k$_1$ (m$^2$)"); A.set_ylabel("predicted log k$_1$ (m$^2$)")
h = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc="C0", mec="k", mew=0.5), plt.Line2D([], [], marker="o", ls="", ms=5, mfc="w", mec="C3", mew=1.0)]
A.legend(h, ["same slip for all (mean 0.95 mm), ψ = 2.9°, rms 0.17", "each patch's own slip, ψ = 3.2°, rms 0.38"], fontsize=5.8, loc="upper left", frameon=False)
A.text(0.97, 0.03, "s3.2 not shown: slip < 0.2 mm,\nmode I dominated (Krietsch et al., 2020)", transform=A.transAxes, ha="right", va="bottom", fontsize=5.6, color="0.35")
A.set_title("a.", loc="left", fontweight="bold")
B = ax[1]; rng = np.random.default_rng(3)
for i, (flag, lab) in enumerate(((True, "stimulated\n(n = 6)"), (False, "not injected\n(n = 10)"))):
    d = K[K.stimulated == flag]; xj = i + rng.uniform(-0.12, 0.12, len(d))
    for (iv, r), xx in zip(d.iterrows(), xj):
        m = mk(H.loc[iv, "shear_zone"]) if flag else "o"
        hs5 = iv in ("prp2p1", "prp1p2")
        if iv in ("prp2p1", "prp2p2", "prp1p2", "inj2p5", "prp1p1"): B.annotate(iv + (" (HS5 P1)" if iv == "prp2p1" else " (HS5 P2)" if iv == "prp1p2" else ""), (xx, r.db_um), xytext={"inj2p5": (6, 2), "prp1p1": (-30, 3)}.get(iv, (6, -2)), textcoords="offset points", fontsize=5.6, color="0.45")
        B.scatter(xx, r.db_um, marker=m, s=26, c="C0" if flag else ("w" if hs5 else "0.6"), edgecolor="k" if flag else ("0.4" if hs5 else "none"), lw=0.5 if flag else 0.9, zorder=3)
    B.plot([i - 0.25, i + 0.25], [d.db_um.median()]*2, c="k", lw=1.8, zorder=4)
B.axhline(0, c="0.7", lw=0.6); B.set_xticks([0, 1], ["stimulated\n(n = 6)", "not injected\n(n = 10)"]); B.set_xlim(-0.6, 1.6)
B.set_ylabel("aperture change Δb (µm)"); B.text(0.03, 0.97, "medians 50 vs 2 µm; p = 0.04\nwithout HS5 P1/P2 (open): p = 0.01", transform=B.transAxes, ha="left", va="top", fontsize=6)
B.set_title("b.", loc="left", fontweight="bold")
for a_ in ax:
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
fig.savefig("figS_own_slip_control.png", dpi=250, bbox_inches="tight")
