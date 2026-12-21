"""Scale dependence of fault permeability. a: pulse tests vs radius of investigation (S = 1e-5), pre and post; b: cross-hole constant-rate
tests vs pair distance, pre and post (with the seismic triggering front); c: slopes per method and phase. k = T * 10^dk."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
P = pd.read_csv("data/refit_pulse_tests.csv"); P = P[P.use == True]; R = pd.read_csv("data/radius_of_investigation.csv")
dk = P.groupby("interval").dk.mean(); P = P.merge(R[["test", "r_S5"]], on="test", how="inner")
o = pd.read_csv("data/connectivity_indicators.csv"); o = o[o.source.isin(dk.index) & o.obs.isin(dk.index)].copy()
o["logk"] = np.log10(o.T_theis) + 0.5*(dk.loc[o.source].values + dk.loc[o.obs].values)
F = pd.read_csv("data/seismic_front_vs_cri.csv", index_col=0)
lv = lambda r: np.log10(np.asarray(r, float)); COL = {"pre": "0.55", "post": "C0"}
fig = plt.figure(figsize=(5.4, 3.9), layout="constrained"); gs = fig.add_gridspec(2, 2, width_ratios=[1, 0.85], height_ratios=[1, 1])
A = fig.add_subplot(gs[0, 0]); B = fig.add_subplot(gs[1, 0], sharex=A); C = fig.add_subplot(gs[:, 1]); fits = {}
for ax_, nm, mk in ((A, "pulse tests", "s"), (B, "cross-hole tests", "o")):
    for ph in ("pre", "post"):
        if nm == "pulse tests": d = P[P.campaign == ph]; x, y = lv(d.r_S5), d.logk.values
        else: d = o[o.phase == ph]; x, y = lv(d.r), d.logk.values
        ax_.scatter(10**x, y, marker=mk, s=6, facecolor="none" if ph == "pre" else COL[ph], edgecolor=COL[ph] if ph == "pre" else "none", lw=0.5, alpha=0.4, zorder=2)
        edges = np.arange(np.floor(x.min()*4)/4, x.max() + 0.25, 0.25); idx = np.digitize(x, edges)
        for b_ in np.unique(idx):
            m = idx == b_
            if m.sum() < 3: continue
            xm, ym = np.median(x[m]), np.median(y[m]); q1, q3 = np.percentile(y[m], [25, 75])
            ax_.errorbar(10**xm, ym, yerr=[[ym - q1], [q3 - ym]], fmt=mk, ms=5, c=COL[ph], mfc="w" if ph == "pre" else COL[ph], mec=COL[ph], mew=1.0, elinewidth=0.9, capsize=0, zorder=5)
        f = stats.linregress(x, y); fits[(nm, ph)] = (f, len(x))
        xx = np.linspace(x.min(), x.max(), 20); ax_.plot(10**xx, f.intercept + f.slope*xx, c=COL[ph], lw=1.4, zorder=4)
    x0 = np.array([0.1, 100]); ax_.plot(x0, -15.6 + 1.8*np.log10(x0/3.0), c="k", lw=0.8, ls=":", zorder=1)
    ax_.set_ylabel("log k (m$^2$)")
for hs, r in F.iterrows():
    L = o[((o.source == r.interval) | (o.obs == r.interval)) & (o.phase == "pre")]
    if len(L): B.scatter(r.r90_m, np.log10(r.D_seis_95*L.S_theis.median()) + dk.loc[r.interval], marker="*", s=55, c="C3", lw=0, zorder=5)
A.set_xscale("log"); A.set_xlim(0.1, 100); A.set_ylim(-18.0, -12.4); A.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
A.tick_params(labelbottom=False); B.set_ylim(-16.0, -12.4); A.text(0.03, 0.96, "pulse tests", transform=A.transAxes, fontsize=7, va="top")
B.text(0.03, 0.96, "cross-hole constant-rate tests", transform=B.transAxes, fontsize=7, va="top")
A.set_xlabel(""); B.set_xlabel("radius of investigation / pair distance (m)")
A.set_title("a", loc="left", fontweight="bold"); B.set_title("b", loc="left", fontweight="bold")
pos = {("pulse tests", "pre"): 0, ("pulse tests", "post"): 1, ("cross-hole tests", "pre"): 2.6, ("cross-hole tests", "post"): 3.6}
for k_, xp in pos.items():
    f, n = fits[k_]; ph = k_[1]
    C.errorbar(xp, f.slope, yerr=1.96*f.stderr, fmt="s" if k_[0] == "pulse tests" else "o", ms=5.5, c=COL[ph], mfc="none" if ph == "pre" else COL[ph], capsize=3, lw=1.1)
    C.text(xp + 0.15, f.slope, f"{f.slope:.2f}\n±{1.96*f.stderr:.2f}\nn={n}", fontsize=5.3, va="center")
C.axhline(1.8, c="k", lw=0.8, ls=":"); C.text(4.5, 1.83, "global (spherical)", fontsize=5.5, ha="right", va="bottom"); C.axhline(0, c="0.7", lw=0.6)
C.set_xticks([0, 1, 2.6, 3.6], ["pre", "post", "pre", "post"]); C.set_xlim(-0.5, 4.6)
C.text(0.5, -0.08, "pulse tests", transform=C.get_xaxis_transform(), ha="center", va="top", fontsize=7)
C.text(3.1, -0.08, "cross-hole tests", transform=C.get_xaxis_transform(), ha="center", va="top", fontsize=7)
C.set_ylabel("scale exponent (orders of k per order of radius)"); C.set_title("c", loc="left", fontweight="bold")
h = [plt.Line2D([], [], marker="s", ls="-", ms=5, mfc="w", mec="0.55", c="0.55"), plt.Line2D([], [], marker="s", ls="-", ms=5, mfc="C0", mec="C0", c="C0"),
     plt.Line2D([], [], marker="o", ls="-", ms=5, mfc="w", mec="0.55", c="0.55"), plt.Line2D([], [], marker="o", ls="-", ms=5, mfc="C0", mec="C0", c="C0"),
     plt.Line2D([], [], marker="*", ls="", ms=8, mfc="C3", mec="none"), plt.Line2D([], [], c="k", lw=0.8, ls=":"), plt.Line2D([], [], ls="", marker="")]
fig.legend(h, ["pulse tests, pre", "pulse tests, post", "cross-hole, pre", "cross-hole, post", "seismic front (5 HS)", "global scaling ≈1.8 per order of radius (position arbitrary)", "large markers: binned median ± IQR; lines: fits"],
           loc="outside lower center", ncol=3, fontsize=5.8, frameon=False, columnspacing=1.0)
fig.savefig("figS_scale_dependence.png", dpi=250, bbox_inches="tight")
