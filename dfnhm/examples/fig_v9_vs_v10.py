"""Figure: v9 vs v10 - complexity (fitted parameters, conditioning targets, data left for testing) and held-out errors vs field (log rev 312-315)."""
import glob, re, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import analyse_v7 as V
plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.8, "font.family": "DejaVu Sans"})
OUT = 'out/concept_campaign'; U = V.U; K = V.K; fD = V.F.dlogD_theis.values; fS = V.F.dlogS_theis.values; C9, C10 = "#1f77b4", "#2ca02c"
def load(tag):
    X = {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/patch_[0-9]*.pkl')}
    return {s: X[s] for s in sorted(X) if 27 <= s <= 50}
i58 = [j for j, k in enumerate(K) if U[j] and 'inj1p5' in k]; j45 = K.index(('inj1p4', 'inj1p5'))
jc = [K.index(('prp1p2', 'inj1p3')), K.index(('inj2p4', 'prp1p2'))]
def stats(tag):
    X = load(tag); s = list(X); A = V.arr(X, s, 'HS1', 1); AS = V.arr(X, s, 'HS1', 2); med = np.nanmedian(A, 0); ok = U & np.isfinite(med) & np.isfinite(fD)
    return {"pair pattern\n(1 − ρ, model vs field)": 1 - spearmanr(med[ok], fD[ok])[0],
            "mean Δlog D": abs(np.nanmedian(np.nanmean(A[:, U], 1)) - np.nanmean(fD[U])),
            "mean Δlog S$_{app}$": abs(np.nanmedian(np.nanmean(AS[:, U], 1)) - np.nanmean(fS[U])),
            "share of gain on\nHS8 (inj1p5) pairs": abs(np.nanmedian([np.nansum(A[a, i58]) / np.nansum(A[a, U]) for a in range(len(s))]) - np.nansum(fD[i58]) / np.nansum(fD[U])),
            "inj1p4 → inj1p5": abs(np.nanmedian(A[:, j45]) - fD[j45]),
            "pairs ending at a\nclosed interval (mean)": np.nanmean([abs(np.nanmedian(A[:, j]) - fD[j]) for j in jc])}
S9, S10 = stats('_v9_test'), stats('_v10')
fig = plt.figure(figsize=(180/25.4, 92/25.4))
a1 = fig.add_axes([0.13, 0.3, 0.27, 0.6]); a2 = fig.add_axes([0.6, 0.18, 0.38, 0.72])
cats = ["fitted\nparameters", "field data left\nfor testing"]
v9 = [10, 33]; v10 = [20, 23]   # v9: 6 interval openings + lambda; targets: 6 interval gains + field mean dlogD; test: 23 pairs + 10 monitoring intervals
y = np.arange(len(cats)); h = 0.36
a1.barh(y + h/2, v9, h, color=C9, label="v9"); a1.barh(y - h/2, v10, h, color=C10, label="v10")
for i in range(len(cats)):
    a1.text(v9[i] + 0.5, y[i] + h/2, str(v9[i]), va="center", fontsize=6.5); a1.text(v10[i] + 0.5, y[i] - h/2, str(v10[i]), va="center", fontsize=6.5)
a1.set_yticks(y); a1.set_yticklabels(cats); a1.invert_yaxis(); a1.set_xlim(0, 40); a1.set_xlabel("count")
a1.legend(frameon=False, loc="upper right", fontsize=6.5)
a1.text(-0.42, -0.28, "v9: 6 interval openings + λ (field mean Δlog D) + T shift, slab height, source type (pre-stimulation data).\nv10: 16 interval openings/closures; λ, shift, slab height, source type inherited from v9.\nTesting data: 23 usable interval pairs (+10 monitoring intervals for v9 only).",
        transform=a1.transAxes, fontsize=5.6, color="0.3", va="top")
names = list(S9); yy = np.arange(len(names))
for i, n in enumerate(names):
    e9, e10 = S9[n], S10[n]; a2.plot([e9, e10], [i, i], c="0.8", lw=1.2, zorder=1)
    a2.scatter(e9, i, s=30, c=C9, zorder=3); a2.scatter(e10, i, s=30, c=C10, zorder=3, marker="s")
    win = "v9" if e9 < e10 else "v10"; a2.text(max(e9, e10) + 0.03, i, f"{win} closer", va="center", fontsize=6, color=C9 if win == "v9" else C10)
a2.set_yticks(yy); a2.set_yticklabels(names); a2.invert_yaxis(); a2.set_xlim(0, 1.4)
a2.set_xlabel("distance from field, held-out realisations (lower = better)")
a2.text(1.0, 1.03, "not shown: v10 matches the 10 monitoring intervals by construction;\nv9 predicts them poorly (ρ = +0.18; rev 309)", transform=a2.transAxes, ha="right", va="bottom", fontsize=5.6, color="0.3")
for a in (a1, a2):
    for k_, s_ in a.spines.items(): s_.set_visible(k_ in ("left", "bottom")); s_.set_color("#8a8a8a")
fig.text(0.01, 0.95, "a.", fontweight="bold", fontsize=9); fig.text(0.44, 0.95, "b.", fontweight="bold", fontsize=9)
for e in ("png", "pdf"): fig.savefig(f"/home/claude/audited/figures_out/v9_vs_v10.{e}", dpi=300)
print(pd.DataFrame({'v9': S9, 'v10': S10}).round(3).to_string())
