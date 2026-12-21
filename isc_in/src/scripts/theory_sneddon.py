"""Order-of-magnitude elastic (Sneddon penny-crack) opening during injection vs retained hydraulic aperture.
Pressures and jacking pressures: Krietsch et al. (2020, Solid Earth) Tables 1 and 3; strain ratio: Table 4."""
import numpy as np, pandas as pd
E, NU = 35e9, 0.25                       # granodiorite, nominal (fractured shear zone likely softer -> larger opening)
K = pd.DataFrame({
 "hs":    ["HS2","HS4","HS5","HS3","HS8","HS1"],
 "zone":  ["S1.2","S3.1","S3.2","S1.1","S1.0","S1.3"],
 "interval":["inj1p1","inj1p4","inj1p3","inj1p2","inj1p5","inj2p1"],
 "P_jack_C2":[4.9,7.1,6.9,4.8,5.4,5.6], "P_jack_C4":[4.9,6.8,7.75,4.7,5.2,3.9],
 "P_C3_last":[5.23,7.51,8.85,4.72,5.94,5.97],
 "strain_ratio_rev_perm":[10.1,19.8,222.8,10.0,9.8,4.9]}).set_index("hs")
M = pd.read_csv("data/hs_injection_metrics.csv").set_index("hs"); Pt = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0)
K["P_max"] = M.Pmax; K["a_seis_m"] = Pt.median_dist_m; K["db_hyd_um"] = A.loc[K.interval, "db_um"].values
K["pnet_C3"] = (K.P_C3_last - K.P_jack_C2).clip(lower=0.05)        # sustained net pressure above lift-off
K["pnet_peak"] = K.P_max - K.P_jack_C2
w = lambda p, a: 8*(1 - NU**2)*p*1e6*a/(np.pi*E)*1e6             # max opening, µm (uniform net pressure)
for a in (2.0, 5.0):
    K[f"w_C3_a{a:.0f}"] = w(K.pnet_C3, a); K[f"w_peak_a{a:.0f}"] = w(K.pnet_peak, a)
K["w_C3_aseis"] = w(K.pnet_C3, K.a_seis_m)
K["retained_frac_strain"] = 1/(1 + K.strain_ratio_rev_perm)
K["retained_frac_hyd_vs_peak_a5"] = K.db_hyd_um / K.w_peak_a5
pd.set_option("display.width", 250); print(K.round(3).to_string())
K.to_csv("data/theory_sneddon.csv")
print("\nS1 vs S3 medians:"); print(K.groupby(K.zone.str[:2])[["pnet_C3","pnet_peak","w_C3_a5","w_peak_a5","db_hyd_um","retained_frac_strain","retained_frac_hyd_vs_peak_a5"]].median().round(3))
