"""Permeability change at the six stimulated patches vs Villiger et al. (2020, Solid Earth, Table 1) seismic parameters."""
import numpy as np, pandas as pd
from scipy import stats
V = pd.DataFrame({
 "hs": ["HS2","HS4","HS5","HS3","HS8","HS1"],
 "located": [63,3103,632,53,450,56], "detected": [1202,5607,2452,303,3703,559],
 "MA_max": [-3.57,-2.76,-2.51,-3.50,-3.13,-3.27],
 "b": [1.69,1.36,1.03,1.93,1.61,1.93], "b_err": [0.26,0.04,0.05,0.37,0.12,0.39],
 "Sigma": [-5.8,-3.0,-2.4,-7.6,-4.9,-6.6],
 "A_act": [68.5,210.8,284.7,97.9,112.8,137.4],
 "eff_inj": [3.99e-5,2.45e-4,6.29e-5,7.46e-5,1.03e-4,5.81e-4],
 "ratio_seis_def": [1.5e-3,7.7e-3,np.nan,1.3e-3,3.7e-3,1.8e-2]}).set_index("hs")
MU = 30e9
D = pd.Series({"HS2":0.95e-3,"HS4":1.1e-3,"HS5":np.nan,"HS3":1.25e-3,"HS8":0.5e-3,"HS1":0.75e-3})   # ATV slip (Villiger: 0.95 HS2, 1.25 HS3; others Krietsch Table 1 mid)
V["M0_total"] = MU*(0.5*V.A_act)*(0.25*D)                    # Villiger 'average' total-deformation moment
V["M0_seis_def"] = V.ratio_seis_def*V.M0_total
# hydraulic energy route (for HS5 and as cross-check)
Eh = {}
for hs in V.index:
    s = pd.read_csv(f"data/hs_series/{hs}_injection.csv"); dt = np.gradient(s.t_min.values*60)
    Eh[hs] = np.sum(np.clip(s.p_MPa.values, 0, None)*1e6*np.clip(s.flow_Lmin.values, 0, None)/60e3*dt)   # J
V["E_hyd_kJ"] = pd.Series(Eh)/1e3
for ds in (1e6, 0.1e6):
    V[f"M0_seis_hyd_{ds/1e6:g}"] = V.eff_inj*MU/ds*pd.Series(Eh)
print(V[["M0_seis_def", "M0_seis_hyd_1", "M0_seis_hyd_0.1"]].map(lambda x: f"{x:.2e}"))
# --- rupture areas (Brune, single source), Mw = MA (Villiger calibration)
r_brune = lambda M0, ds: (7*M0/(16*ds))**(1/3)
V["M0_max"] = 10**(1.5*V.MA_max + 9.045)
V["Mw_cum"] = (np.log10(V.M0_seis_def) - 9.045)/1.5
for ds, t in ((1e6, "1"), (0.1e6, "0.1")):
    V[f"A_max_{t}"] = np.pi*r_brune(V.M0_max, ds)**2
    V[f"A_cum_{t}"] = np.pi*r_brune(V.M0_seis_def, ds)**2
Hm = pd.read_csv("data/hs_injection_metrics.csv").set_index("hs"); Pt = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)
V["zone"] = Hm.zone; V["logk0"] = Hm.logk0; V["dlogk"] = Hm.dlogk; V["db_um"] = A.loc[Pt.loc[V.index, "interval"], "db_um"].values
V["res_k"] = V.dlogk - (-5.87 - 0.469*V.logk0)
V["rupt_frac_cum_1"] = V.A_cum_1/V.A_act
pd.set_option("display.width", 250)
print(V[["zone","MA_max","b","b_err","Sigma","A_act","Mw_cum","A_max_1","A_max_0.1","A_cum_1","A_cum_0.1","rupt_frac_cum_1","logk0","dlogk","res_k","db_um"]].round(3).to_string())
print("\nradius range (1 / 0.1 MPa), cumulative:", r_brune(V.M0_seis_def, 1e6).min().round(2), r_brune(V.M0_seis_def, 1e6).max().round(2), "/",
      r_brune(V.M0_seis_def, 0.1e6).min().round(2), r_brune(V.M0_seis_def, 0.1e6).max().round(2))
rows = []
for col in ("MA_max", "A_max_1", "A_cum_1", "rupt_frac_cum_1", "b", "Sigma", "A_act", "located"):
    d = V.dropna(subset=[col])
    for y in ("dlogk", "res_k", "db_um", "logk0"):
        r = stats.spearmanr(d[col], d[y]); rows.append((col, y, len(d), r.statistic, r.pvalue))
T = pd.DataFrame(rows, columns=["x", "y", "n", "rho", "p"]).pivot(index="x", columns="y", values=["rho", "p"]).round(2); print(T)
V.to_csv("data/villiger_compare.csv")
