"""Gap between local (pulse-test) and network-scale (cross-hole) permeability, before and after stimulation.
Per interval: median pulse-test log k and median cross-hole log k of all links touching the interval (k = T * 10^dk)."""
import numpy as np, pandas as pd
from scipy import stats
P = pd.read_csv("data/refit_pulse_tests.csv"); P = P[P.use == True]; dk = P.groupby("interval").dk.mean()
o = pd.read_csv("data/connectivity_indicators.csv"); o = o[o.source.isin(dk.index) & o.obs.isin(dk.index)].copy()
o["logk"] = np.log10(o.T_theis) + 0.5*(dk.loc[o.source].values + dk.loc[o.obs].values)
rows = []
for iv in dk.index:
    for ph in ("pre", "post"):
        p = P[(P.interval == iv) & (P.campaign == ph)].logk; c = o[((o.source == iv) | (o.obs == iv)) & (o.phase == ph)].logk
        rows.append(dict(interval=iv, phase=ph, k_pulse=p.median() if len(p) else np.nan, n_pulse=len(p), k_xh=c.median() if len(c) else np.nan, n_xh=len(c)))
G = pd.DataFrame(rows); G["gap"] = G.k_xh - G.k_pulse; G.to_csv("data/scale_gap_by_interval.csv", index=False)
W = G.pivot(index="interval", columns="phase", values="gap").dropna(); print(G.round(2).to_string(index=False))
print("\nintervals with gap before and after:", len(W)); print("median gap pre %.2f post %.2f; median change %.2f" % (W.pre.median(), W.post.median(), (W.post - W.pre).median()))
print("Wilcoxon paired p = %.3f; gap decreased in %d of %d" % (stats.wilcoxon(W.pre, W.post).pvalue, (W.post < W.pre).sum(), len(W)))
for ph in ("pre", "post"):
    print(ph, "all tests: median pulse %.2f, median cross-hole %.2f, gap %.2f; Mann-Whitney p %.4f" % (P[P.campaign == ph].logk.median(), o[o.phase == ph].logk.median(),
          o[o.phase == ph].logk.median() - P[P.campaign == ph].logk.median(), stats.mannwhitneyu(P[P.campaign == ph].logk, o[o.phase == ph].logk).pvalue))
