"""Test 3: permeability change at non-injected intervals vs nearby seismicity. Test 4: stimulation-scale breakdown, hydraulic energy and
seismic efficiency vs permeability change (n = 6)."""
import numpy as np, pandas as pd
from scipy import stats
cat = pd.read_csv("data/seismic_catalogue_viewer.csv").dropna(subset=["MA"]); X = cat[["x","y","z"]].values; M0 = 10**(1.5*cat.MA.values)
mid = pd.read_csv("data/interval_midpoints.csv", index_col=0); K = pd.read_csv("data/pre_post_interval_k.csv", index_col=0)
ST = ["inj1p4","inj1p1","inj1p3","inj2p1","inj1p2","inj1p5"]
K = K.dropna(subset=["logk0","logk1"]).copy(); K["injected"] = K.index.isin(ST)
rows = []
for iv, r in K.iterrows():
    p = mid.loc[iv, ["x","y","z"]].values.astype(float); d = np.linalg.norm(X - p, axis=1)
    rec = dict(interval=iv, injected=r.injected, logk0=r.logk0, dlogk=r.dlogk, dmin_m=d.min(), d_median_nearest10=np.sort(d)[:10].mean())
    for R in (2, 3, 5):
        m = d < R; rec[f"N_{R}m"] = m.sum(); rec[f"lgM0_{R}m"] = np.log10(M0[m].sum() + 1e-8)
    rows.append(rec)
T3 = pd.DataFrame(rows).set_index("interval"); T3.round(3).to_csv("data/test3_interval_seismicity.csv")
pd.set_option("display.width", 220); print(T3.round(2).to_string())
NI = T3[~T3.injected]
print("\nTest 3, non-injected intervals (n = %d): Spearman with dlogk" % len(NI))
for c in ["dmin_m", "d_median_nearest10", "N_2m", "N_3m", "N_5m", "lgM0_3m", "lgM0_5m"]:
    s = stats.spearmanr(NI[c], NI.dlogk); print(f"  {c:20s} rho = {s.statistic:+.2f}  p = {s.pvalue:.2f}")
s = stats.spearmanr(NI["dmin_m"], NI.dlogk.abs()); print(f"  |dlogk| vs dmin       rho = {s.statistic:+.2f}  p = {s.pvalue:.2f}")
s = stats.spearmanr(NI["N_5m"], NI.dlogk.abs()); print(f"  |dlogk| vs N_5m       rho = {s.statistic:+.2f}  p = {s.pvalue:.2f}")
# ---------- Test 4
M = pd.read_csv("data/hs_injection_metrics.csv", index_col=0)
rows = []
for hs in M.index:
    d = pd.read_csv(f"data/hs_series/{hs}_injection.csv"); q = d.flow_Lmin.clip(lower=0).values/60000.0; p = d.p_MPa.clip(lower=0).values*1e6; t = d.t_min.values*60
    E = np.trapezoid(p*q, t)                                                   # hydraulic energy injected (J)
    c = cat[cat.hs == hs]; m0 = (10**(1.5*c.MA)).sum()
    rows.append(dict(hs=hs, E_MJ=E/1e6, log_sumM0_rel=np.log10(m0), log_eff_rel=np.log10(m0/E), breakdown_MPa=M.loc[hs, "Pmax"] - M.loc[hs, "P_plateau_last"]))
T4 = M.join(pd.DataFrame(rows).set_index("hs")); T4.round(3).to_csv("data/test4_stimulation_scale.csv")
print("\n", T4[["zone","logk0","dlogk","II_ratio","breakdown_MPa","E_MJ","log_sumM0_rel","log_eff_rel"]].round(2).to_string())
print("\nTest 4 (n = 6): Pearson r / Spearman rho with dlogk, and partial r controlling logk0")
def partial(x, y, z):
    rx = x - np.polyval(np.polyfit(z, x, 1), z); ry = y - np.polyval(np.polyfit(z, y, 1), z); return stats.pearsonr(rx, ry)
for c in ["II_ratio", "breakdown_MPa", "E_MJ", "log_sumM0_rel", "log_eff_rel"]:
    r = stats.pearsonr(T4[c], T4.dlogk); s = stats.spearmanr(T4[c], T4.dlogk); pr = partial(T4[c].values, T4.dlogk.values, T4.logk0.values)
    print(f"  {c:15s} r = {r.statistic:+.2f} (p={r.pvalue:.2f})  rho = {s.statistic:+.2f}  partial r|k0 = {pr.statistic:+.2f} (p={pr.pvalue:.2f})")
r = stats.pearsonr(T4.breakdown_MPa, T4.log_eff_rel); print(f"  breakdown vs seismic efficiency: r = {r.statistic:+.2f} (p={r.pvalue:.2f})")
r = stats.pearsonr(T4.II_ratio, T4.log_eff_rel); print(f"  injectivity gain vs seismic efficiency: r = {r.statistic:+.2f} (p={r.pvalue:.2f})")
