"""Two panels: links that gained (a) and lost (b) connectivity after stimulation."""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load
MODEL = sys.argv[1] if len(sys.argv) > 1 else "theis"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
bh, tun, pk = load(); M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
P = np.vstack([v for k, v in bh.items() if k in ("INJ1","INJ2","PRP1","PRP2","PRP3")]); c0 = P.mean(0)
_, _, Vt = np.linalg.svd(P - c0, full_matrices=False)
pr = lambda X: np.c_[(np.atleast_2d(X) - c0) @ Vt[1], -(np.atleast_2d(X) - c0) @ Vt[0]]
o = pd.read_csv("data/connectivity_indicators.csv")
o["C"] = -np.log10(o.S_theis) if MODEL == "theis" else np.log10(o.D_barker)
o = o[o.source.str[:4] != o.obs.str[:4]].copy()
lo, hi = np.nanmin(o.C), np.nanmax(o.C); o["Cn"] = (o.C - lo)/(hi - lo)
rows = []
for (s, r), g in o.groupby(["source", "obs"]):
    pre, post = g[g.phase == "pre"].Cn, g[g.phase == "post"].Cn
    a = pre.iloc[0] if len(pre) else 0.0; b = post.iloc[0] if len(post) else 0.0
    if np.isfinite(a) and np.isfinite(b): rows.append((s, r, b - a, len(pre) > 0, len(post) > 0))
DL = pd.DataFrame(rows, columns=["source", "obs", "dC", "had_pre", "has_post"]); DMAX = DL.dC.abs().max()
W = lambda x: 0.25*(7.0/0.25)**x; LW = lambda x: 0.6*W(x)
CM = {"gain": LinearSegmentedColormap.from_list("g", ["#b9c9ef", "#5f8fe0", "#1f5fc9", "#08245e"]),
      "loss": LinearSegmentedColormap.from_list("l", ["#cdb8e6", "#9b6fc6", "#5b2a86", "#2a0845"])}
coll = np.array([v[0] for k, v in bh.items() if k in ("INJ1","INJ2","PRP1","PRP2","PRP3")]).mean(0)
polys = []
for t in tun:
    if np.min(np.linalg.norm(t["v"] - coll, axis=1)) > 12 or np.ptp(t["v"][:, 2]) > 10 and t["v"][:, 2].mean() > 40: continue
    p = pr(t["v"]); polys += [p[[a, b, cc]] for a, b, cc in zip(t["i"], t["j"], t["k"])]
SRC = ["inj1p1","inj1p4","inj2p4","inj2p5","prp1p1","prp1p2","prp1p3","prp2p2","inj1p2","inj1p3","inj1p5"]
fig, axs = plt.subplots(1, 2, figsize=(7.48, 4.3), layout="constrained")
for ax, kind, lab in zip(axs, ["gain", "loss"], "ab"):
    sub = DL[DL.dC > 0] if kind == "gain" else DL[DL.dC < 0]
    ax.add_collection(PolyCollection(polys, facecolor="#e4e4e4", edgecolor="none", zorder=0))
    for k, v in bh.items():
        if k not in ("INJ1","INJ2","PRP1","PRP2","PRP3","SBH4","FBS1","FBS2"): continue
        p = pr(v); main = k[:3] in ("INJ", "PRP")
        ax.plot(p[:, 0], p[:, 1], c="#d4d4d4", lw=0.9 if main else 0.5, zorder=1)
        if main: ax.text(p[-1, 0], p[-1, 1] - 1.2, k, ha="center", va="top", fontsize=6, color="#7a7a7a")
    for _, r in sub.reindex(sub.dC.abs().sort_values().index).iterrows():
        a, b = pr(M.loc[r.source].values)[0], pr(M.loc[r.obs].values)[0]
        ax.plot([a[0], b[0]], [a[1], b[1]], c=CM[kind](abs(r.dC)/DMAX), lw=LW(abs(r.dC)/DMAX), alpha=.85, zorder=2, solid_capstyle="round")
    mp = pr(M.values); ax.scatter(mp[:, 0], mp[:, 1], s=7, c="white", edgecolor="#555555", lw=.5, zorder=4)
    for s in SRC: p = pr(M.loc[s].values)[0]; ax.scatter(*p, marker="*", s=48, c="#ffd23f", edgecolor="#222222", lw=.4, zorder=5)
    ax.set_aspect("equal"); ax.set_xlim(-20, 17); ax.set_ylim(-31, 6); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("#9a9a9a"); sp.set_linewidth(0.7)
    ax.text(0.0, 1.0, f"{lab}.", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
    nnew = int((~sub.had_pre).sum()); nlost = int((~sub.has_post).sum())
    extra = f", {nnew} new" if kind == "gain" else f", {nlost} lost"
    ax.set_title(("increased" if kind == "gain" else "decreased") + f" connectivity ({len(sub)} links{extra})", fontsize=8)
    sm = plt.cm.ScalarMappable(cmap=CM[kind], norm=plt.Normalize(0, DMAX) if kind == "gain" else plt.Normalize(-DMAX, 0))
    if kind == "loss": sm = plt.cm.ScalarMappable(cmap=CM[kind].reversed(), norm=plt.Normalize(-DMAX, 0))
    cb = fig.colorbar(sm, ax=ax, orientation="horizontal", shrink=0.6, pad=0.02, aspect=30)
    cb.set_label("ΔC (" + ("Theis, −log S" if MODEL == "theis" else "Barker, log D") + ")", fontsize=7); cb.ax.tick_params(labelsize=6.5)
axs[0].plot([-19, -14], [-29.5, -29.5], c="k", lw=1.1); axs[0].text(-16.5, -29.0, "5 m", ha="center", va="bottom", fontsize=6)
h = [plt.Line2D([], [], c="#4a4a4a", lw=LW(v/DMAX), solid_capstyle="round") for v in (0.2, 0.5, 0.8)] + [plt.Line2D([], [], ls="", marker="*", ms=7, mfc="#ffd23f", mec="#222222")]
fig.legend(h, ["|ΔC| = 0.2", "|ΔC| = 0.5", "|ΔC| = 0.8", "cross-hole test sources"], fontsize=6.5, loc="outside lower center", ncol=4, frameon=True, fancybox=False, edgecolor="0.8")
fig.savefig(f"figS_connectivity_split_{MODEL}.png", dpi=300, bbox_inches="tight", pad_inches=0.03); fig.savefig(f"figS_connectivity_split_{MODEL}.pdf", bbox_inches="tight", pad_inches=0.03)
print(MODEL, "gain", (DL.dC > 0).sum(), "loss", (DL.dC < 0).sum(), "zero", (DL.dC == 0).sum())
