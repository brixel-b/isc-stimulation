"""Three theory checks: a. scale-gap decomposition; b. elastic (Sneddon) transient opening vs retained Δb; c. static stress transfer vs mid-field Δb."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D as L
INK, INK2 = "#222222", "#6b6b6b"; C_OPEN, C_CLOSE, C_NS = "#1b9e77", "#d95f02", "#9a9a9a"; BLUE = "#1f5fc9"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
G = pd.read_csv("data/theory_gap_decomposition.csv", index_col=0)
K = pd.read_csv("data/theory_sneddon.csv", index_col=0)
S = pd.read_csv("data/stress_transfer_dsn.csv", index_col=0)
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.75), layout="constrained")
# a. gap decomposition
a = ax[0]; a.axhline(0, c="0.75", lw=0.6); a.axvline(0, c="0.75", lw=0.6)
lim = (-1.3, 2.0); a.plot(lim, lim, c="0.8", lw=0.6, ls=(0, (3, 2)))
for iv, r in G.iterrows():
    a.scatter(r.dpulse, r.dxh, s=26, marker="o" if r.inj else "s", c=BLUE if r.inj else "0.7", edgecolor=INK if r.inj else "white", lw=0.5, zorder=3)
a.set_xlim(*lim); a.set_ylim(*lim); a.set_aspect("equal")
a.set_xlabel("Δlog k, pulse tests (local)"); a.set_ylabel("Δlog k, cross-hole (network)")
gi, gn = G[G.inj], G[~G.inj]
a.text(0.03, 0.97, f"gap closure: {G.dgap.mean():+.2f} orders\nlocal share: {(-G.dpulse.mean()/G.dgap.mean())*100:.0f}%\nstimulated: Δk$_{{pulse}}$ {gi.dpulse.mean():+.2f}, Δk$_{{xh}}$ {gi.dxh.mean():+.2f}",
       transform=a.transAxes, va="top", fontsize=5.8, color=INK2)
a.text(1.75, 1.85, "1:1", fontsize=5.8, color="0.6", ha="right")
a.legend([L([], [], ls="", marker="o", ms=5, mfc=BLUE, mec=INK, mew=.5), L([], [], ls="", marker="s", ms=5, mfc="0.7", mec="w")], ["injection interval", "other interval"],
         fontsize=5.8, loc="lower left", frameon=True, fancybox=False, edgecolor="0.8", handletextpad=0.2)
# b. transient vs retained
b = ax[1]; x = np.arange(len(K)); order = K.sort_values("zone").index; K = K.loc[order]
b.bar(x - 0.2, K.w_peak_a5, width=0.38, color="#c9d9f2", edgecolor="none", label="elastic, peak pressure")
b.bar(x + 0.2, K.w_C3_a5, width=0.38, color="#7fa7de", edgecolor="none", label="elastic, sustained (C3)")
b.scatter(x, K.db_hyd_um, s=24, c=C_OPEN, edgecolor=INK, lw=0.5, zorder=3, marker="D", label="retained Δb (pulse tests)")
b.set_yscale("log"); b.set_ylim(1, 4000); b.set_xticks(x); b.set_xticklabels([f"{h}\n{z}" for h, z in zip(K.index, K.zone)], fontsize=5.8)
b.set_ylabel("opening (µm)")
for xi, (h, r) in zip(x, K.iterrows()):
    b.text(xi, 2600, (f"{100*r.retained_frac_strain:.0f}%" if r.retained_frac_strain >= 0.01 else f"{100*r.retained_frac_strain:.1f}%"), ha="center", fontsize=5.5, color=INK2)
b.text(-0.6, 3500, "permanent / peak strain (FBG):", fontsize=5.5, color=INK2, va="bottom")
b.legend(fontsize=5.6, loc="lower left", frameon=True, fancybox=False, edgecolor="0.8", handletextpad=0.3, borderpad=0.4)
# c. stress transfer
c = ax[2]; c.axhline(0, c="0.75", lw=0.6); c.axvline(0, c="0.75", lw=0.6)
c.axhspan(0, 160, xmin=0.5, xmax=1, color="#eef7f3", lw=0, zorder=0); c.axhspan(-60, 0, xmin=0, xmax=0.5, color="#eef7f3", lw=0, zorder=0)
for iv, r in S.iterrows():
    cc = (C_OPEN if r.db_um > 0 else C_CLOSE) if r.sig else C_NS
    lo, hi = min(r.a3, r.a5), max(r.a3, r.a5)
    c.plot([lo, hi], [r.db_um]*2, c=cc, lw=1.0, alpha=.7, zorder=2)
    c.scatter(r.a5, r.db_um, s=24, c=cc, edgecolor="white" if not r.sig else INK, lw=0.5, zorder=3, marker="s")
    off = {"prp1p1": (-28, 4), "inj2p5": (4, -9)}.get(iv, (4, 3))
    if r.sig: c.annotate(iv, (r.a5, r.db_um), xytext=off, textcoords="offset points", fontsize=5.6, color="0.35")
c.set_xlim(-0.6, 0.6); c.set_ylim(-50, 150)
c.set_xlabel("static Δσ$_n$ on interval fracture (MPa)\n(+ = unclamping; patch radius 3–5 m)"); c.set_ylabel("aperture change Δb (µm)")
c.text(0.97, 0.97, "shaded: sign predicted\nagreement 2/5 (chance)", transform=c.transAxes, ha="right", va="top", fontsize=5.8, color=INK2)
for x_, l in zip(ax, "abc"):
    x_.set_title(l + ".", loc="left", fontweight="bold")
    for sp in ("top", "right"): x_.spines[sp].set_visible(False)
fig.savefig("figS_theory_tests.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_theory_tests.pdf", bbox_inches="tight")
