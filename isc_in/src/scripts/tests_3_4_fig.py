import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7.5, "font.family": "DejaVu Sans"})
T3 = pd.read_csv("data/test3_interval_seismicity.csv", index_col=0); T4 = pd.read_csv("data/test4_stimulation_scale.csv", index_col=0)
fig, ax = plt.subplots(1, 3, figsize=(7.48, 2.6), layout="constrained")
A = ax[0]; NI = T3[~T3.injected]
A.axhline(0, c="0.7", lw=0.6)
A.scatter(NI.dmin_m, NI.dlogk, s=22, c=np.where(NI.dlogk >= 0, "C0", "C3"), edgecolor="k", lw=0.4, zorder=3)
for iv, r in NI.iterrows(): A.annotate(iv, (r.dmin_m, r.dlogk), xytext=(3, 3), textcoords="offset points", fontsize=5.8, color="0.3")
A.set_xscale("log"); A.set_xticks([0.5, 1, 2, 5, 10], ["0.5", "1", "2", "5", "10"]); A.minorticks_off(); A.set_xlabel("distance to nearest located event (m)"); A.set_ylabel("Δlog k (non-injected interval)")
A.text(0.97, 0.97, "n = 10\n|Δlog k| vs distance: ρ = −0.60 (p = 0.07)\nsigned Δlog k: ρ = +0.07 (p = 0.85)", transform=A.transAxes, ha="right", va="top", fontsize=6)
A.set_title("a", loc="left", fontweight="bold")
mk = {z: ("D" if z.startswith("S3") else "o") for z in T4.zone}
B = ax[1]
for hs, r in T4.iterrows():
    B.scatter(r.II_ratio, r.dlogk, marker=mk[r.zone], s=34, c="C0", edgecolor="k", lw=0.5, zorder=3)
    B.annotate(r.zone.lower(), (r.II_ratio, r.dlogk), xytext=(4, -9 if r.zone in ("S1.2",) else 3), textcoords="offset points", fontsize=6, color="0.3")
B.set_xlabel("injectivity gain (first → last cycle)"); B.set_ylabel("Δlog k at injection interval (pulse tests)")
B.text(0.97, 0.05, "r = 0.96 (p = 0.002)\npartial r | k$_0$ = 0.68 (p = 0.14)", transform=B.transAxes, ha="right", va="bottom", fontsize=6)
B.set_title("b", loc="left", fontweight="bold")
C = ax[2]
for hs, r in T4.iterrows():
    C.scatter(r.breakdown_MPa, r.log_eff_rel, marker=mk[r.zone], s=34, c="C0", edgecolor="k", lw=0.5, zorder=3)
    C.annotate(r.zone.lower(), (r.breakdown_MPa, r.log_eff_rel), xytext=(4, 3), textcoords="offset points", fontsize=6, color="0.3")
C.set_xlabel("breakdown: peak − final plateau (MPa)"); C.set_ylabel("log (Σ$M_0$ / hydraulic energy), relative")
C.text(0.97, 0.95, "r = −0.50 (p = 0.31)", transform=C.transAxes, ha="right", va="top", fontsize=6)
C.set_title("c", loc="left", fontweight="bold")
for a_ in ax:
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
fig.savefig("figS_tests_3_4.png", dpi=250, bbox_inches="tight")
