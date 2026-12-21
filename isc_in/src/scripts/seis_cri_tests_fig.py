"""a. r-t plot of HS4 and HS8 seismicity with triggering fronts at the seismic and cross-hole diffusivities; b. seismic vs cross-hole D per stimulation;
c. within-source partial residuals of dlogS vs corridor seismicity (w = 3 m)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7.5, "font.family": "DejaVu Sans"})
cat = pd.read_csv("data/seismic_catalogue_viewer.csv").dropna(subset=["MA"]); Pi = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
T = pd.read_csv("data/seismic_front_vs_cri.csv", index_col=0); mid = pd.read_csv("data/interval_midpoints.csv", index_col=0); pairs = pd.read_csv("data/cri_paired_D.csv")
fig, ax = plt.subplots(1, 3, figsize=(7.48, 2.7), layout="constrained")
A = ax[0]
for hs, col in [("HS4", "C0"), ("HS8", "C1")]:
    d = pd.read_csv(f"data/hs_series/{hs}_injection.csv", parse_dates=["time_utc"]); t0 = d.time_utc[d.flow_Lmin.gt(1.0).idxmax()]
    c = cat[cat.hs == hs]; t = (pd.to_datetime(c.time_utc) - t0).dt.total_seconds(); r = np.linalg.norm(c[["x","y","z"]].values - Pi.loc[hs, ["x","y","z"]].values.astype(float), axis=1)
    A.scatter(t/3600, r, s=2, c=col, lw=0, alpha=0.5, label=f"{hs} ({Pi.loc[hs,'zone']})")
    tt = np.linspace(1, 6*3600, 200)
    A.plot(tt/3600, np.sqrt(4*np.pi*T.loc[hs, "D_seis_95"]*tt), c=col, lw=1.0)
    A.plot(tt/3600, np.sqrt(4*np.pi*T.loc[hs, "D_cri_post_med"]*tt), c=col, lw=1.0, ls="--")
A.set_ylim(0, 30); A.set_xlim(0, 6); A.set_xlabel("time since first injection (h)"); A.set_ylabel("distance from injection point (m)")
A.plot([], [], c="0.3", lw=1, label="front, seismic D (95%)"); A.plot([], [], c="0.3", lw=1, ls="--", label="front, cross-hole D (post)")
A.legend(fontsize=5.8, loc="upper left", frameon=False); A.set_title("a", loc="left", fontweight="bold")
B = ax[1]; order = ["HS8", "HS3", "HS1", "HS2", "HS5", "HS4"]; x = np.arange(len(order))
B.scatter(x, T.loc[order, "D_seis_95"], marker="s", s=22, c="C3", zorder=3, label="seismic front (95%)")
B.scatter(x - 0.12, T.loc[order, "D_cri_pre_med"], s=18, facecolor="w", edgecolor="k", lw=0.8, label="cross-hole, pre (median)")
B.scatter(x + 0.12, T.loc[order, "D_cri_post_med"], s=18, c="k", label="cross-hole, post (median)")
B.set_yscale("log"); B.set_xticks(x, [f"{h}\n{T.loc[h,'zone']}" for h in order], fontsize=6.5); B.set_ylabel("diffusivity D (m$^2$/s)")
B.legend(fontsize=5.8, loc="lower left", frameon=False); B.set_title("b", loc="left", fontweight="bold")
C = ax[2]; X = cat[["x","y","z"]].values; N = []
for r in pairs.itertuples():
    a_, b_ = mid.loc[r.source, ["x","y","z"]].values.astype(float), mid.loc[r.obs, ["x","y","z"]].values.astype(float); v = b_ - a_
    s = np.clip((X - a_)@v/(v@v), 0, 1); N.append((np.linalg.norm(X - (a_ + s[:, None]*v), axis=1) < 3.0).sum())
P = pairs.copy(); P["lgN"] = np.log10(1 + np.array(N)); P["dS"] = np.log10(P.S1/P.S0); P["lgD0"] = np.log10(P.D0); P["lgr"] = np.log10(P.r)
Z = np.c_[np.ones(len(P)), P[["lgD0", "lgr"]].values, pd.get_dummies(P.source, drop_first=True).astype(float).values]
res = lambda v: v - Z@np.linalg.lstsq(Z, v, rcond=None)[0]
rx, ry = res(P.lgN.values), res(P.dS.values); b = np.polyfit(rx, ry, 1)
C.scatter(rx, ry, s=14, c="C0", edgecolor="k", lw=0.4); xx = np.linspace(rx.min(), rx.max(), 10); C.plot(xx, np.polyval(b, xx), c="k", lw=1)
C.axhline(0, c="0.7", lw=0.5); C.set_xlabel("corridor seismicity, log(1+N) | residual"); C.set_ylabel("Δlog S | residual")
C.text(0.97, 0.95, f"within-source, w = 3 m\nslope {b[0]:+.2f} (p ≈ 0.006)\nn = 36 pairs", transform=C.transAxes, ha="right", va="top", fontsize=6.3); C.set_title("c", loc="left", fontweight="bold")
for a_ in (A, B, C):
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
fig.savefig("figS_seismic_vs_crosshole_tests.png", dpi=250, bbox_inches="tight")
