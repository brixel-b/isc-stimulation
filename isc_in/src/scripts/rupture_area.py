"""Per-stimulation seismic rupture area (Brune) vs permeability change. MA treated as Mw (Villiger et al. 2020 calibration)."""
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import ConvexHull
MU = 30e9                                              # as in Villiger et al. (2020)
cat = pd.read_csv("data/seismic_catalogue_viewer.csv").dropna(subset=["MA"])
cat["M0"] = 10**(1.5*cat.MA + 9.045)                   # Mw = 2/3 log10 M0 - 6.03
for ds in (0.1e6, 1e6):
    cat[f"r_{ds/1e6:g}"] = (7*cat.M0/(16*ds))**(1/3); cat[f"A_{ds/1e6:g}"] = np.pi*cat[f"r_{ds/1e6:g}"]**2
Hm = pd.read_csv("data/hs_injection_metrics.csv").set_index("hs"); A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)
Pt = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
SLIP = {"HS2": 0.98e-3, "HS4": 1.1e-3, "HS5": 0.1e-3, "HS3": 1.25e-3, "HS8": 0.5e-3, "HS1": 0.75e-3}
rows = []
for hs, g in cat.groupby("hs"):
    X = g[["x", "y", "z"]].values.astype(float); c = X.mean(0); _, _, V = np.linalg.svd(X - c, full_matrices=False)
    P2 = (X - c) @ V[:2].T; hull = ConvexHull(P2).volume if len(g) >= 4 else np.nan
    M0s = g.M0.sum(); Mw_cum = (np.log10(M0s) - 9.045)/1.5
    rows.append(dict(hs=hs, zone=Hm.loc[hs, "zone"], n=len(g), MA_max=g.MA.max(), MA_med=g.MA.median(), M0_sum=M0s, Mw_cum=Mw_cum,
                     A_sum_0p1=g["A_0.1"].sum(), A_sum_1=g["A_1"].sum(),
                     A_cum_0p1=np.pi*((7*M0s/(16*0.1e6))**(1/3))**2, A_cum_1=np.pi*((7*M0s/(16*1e6))**(1/3))**2,
                     A_activated_hull=hull, logk0=Hm.loc[hs, "logk0"], dlogk=Hm.loc[hs, "dlogk"], db_um=A.loc[Pt.loc[hs, "interval"], "db_um"]))
R = pd.DataFrame(rows).set_index("hs")
R["rupt_frac_0p1"] = R.A_sum_0p1/R.A_activated_hull; R["rupt_frac_1"] = R.A_sum_1/R.A_activated_hull
R["M0_total"] = MU*R.A_activated_hull*0.5*pd.Series(SLIP)*0.25/0.5     # Villiger 'average': 25 % of slip over 50 % of hull area
R["M0_total"] = MU*(0.5*R.A_activated_hull)*(0.25*pd.Series(SLIP))
R["seis_frac"] = R.M0_sum/R.M0_total
R["res_k"] = R.dlogk - (-5.87 - 0.469*R.logk0)          # residual from the k0 power law
pd.set_option("display.width", 250); print(R.drop(columns=["M0_sum", "M0_total"]).round(3).to_string())
print()
for col in ("MA_max", "Mw_cum", "A_sum_0p1", "A_activated_hull", "rupt_frac_0p1", "seis_frac", "n"):
    r1 = stats.spearmanr(R[col], R.dlogk); r2 = stats.spearmanr(R[col], R.res_k); r3 = stats.spearmanr(R[col], R.db_um); r4 = stats.spearmanr(R[col], R.logk0)
    print(f"{col:17s} vs Δlogk ρ={r1.statistic:+.2f} p={r1.pvalue:.2f} | vs residual ρ={r2.statistic:+.2f} p={r2.pvalue:.2f} | vs Δb ρ={r3.statistic:+.2f} p={r3.pvalue:.2f} | vs logk0 ρ={r4.statistic:+.2f}")
R.to_csv("data/hs_rupture_area.csv")
