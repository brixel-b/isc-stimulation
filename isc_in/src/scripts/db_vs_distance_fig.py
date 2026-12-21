import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); K = pd.read_csv("data/pre_post_interval_k.csv", index_col=0)
M = pd.read_csv("data/interval_midpoints.csv", index_col=0); P = pd.read_csv("data/hs_injection_points.csv").set_index("hs"); H = pd.read_csv("data/hs_injection.csv").set_index("interval")
d = {iv: np.linalg.norm(P[["x","y","z"]].values.astype(float) - M.loc[iv, ["x","y","z"]].values.astype(float), axis=1).min() for iv in A.index}
A["dist"] = pd.Series(d); A["z"] = K.loc[A.index, "dlogk"]/K.loc[A.index, "se_d"]
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.8), layout="constrained")
for j, (col, lab) in enumerate((("db_um", "aperture change Δb (µm)"), ("dlogk", "Δlog k"))):
    a = ax[j]; a.axhline(0, c="0.7", lw=0.6); a.axvspan(0, 3, color="#deebfa", lw=0, zorder=0)
    for iv, r in A.iterrows():
        st = r.stimulated; sig = abs(r.z) >= 2
        m = ("D" if H.loc[iv, "shear_zone"].startswith("S3") else "o") if st else "s"
        a.scatter(r.dist, r[col], marker=m, s=30, c=("C0" if st else ("0.45" if sig else "w")), edgecolor="k" if st else "0.45", lw=0.5 if st else 0.8, zorder=3)
        if not st and (sig or iv == "inj2p3"): a.annotate(iv, (r.dist, r[col]), xytext={"prp1p1": (-30, 6), "inj2p5": (5, -7), "prp1p2": (-12, -10)}.get(iv, (4, 3)) if j == 0 else {"prp1p1": (-28, 4), "inj2p3": (5, 4)}.get(iv, (4, 3)), textcoords="offset points", fontsize=5.6, color="0.35")
    a.set_xlabel("distance to nearest injection point (m)"); a.set_ylabel(lab); a.set_xlim(0, 17)
    a.set_title("ab"[j] + ".", loc="left", fontweight="bold")
    for sp in ("top", "right"): a.spines[sp].set_visible(False)
ax[0].text(1.5, 120, "near field:\nall open", fontsize=6, ha="center", color="C0")
h = [plt.Line2D([], [], marker="o", ls="", ms=5, mfc="C0", mec="k", mew=0.5), plt.Line2D([], [], marker="s", ls="", ms=5, mfc="0.45", mec="0.45"),
     plt.Line2D([], [], marker="s", ls="", ms=5, mfc="w", mec="0.45")]
fig.legend(h, ["stimulated (injection) intervals", "not injected, |Δlog k| ≥ 2 s.e.", "not injected, change within 2 s.e."], loc="outside lower center", ncol=3, fontsize=6.3, frameon=False)
fig.savefig("figS_aperture_vs_distance.png", dpi=250, bbox_inches="tight")
