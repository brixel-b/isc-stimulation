"""Test 2: seismicity triggering-front diffusivity (Shapiro r = sqrt(4 pi D t)) per HS stimulation vs cross-hole diffusivity
(Theis D of links touching the stimulated interval, before and after stimulation)."""
import numpy as np, pandas as pd
cat = pd.read_csv("data/seismic_catalogue_viewer.csv"); P = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
o = pd.read_csv("data/connectivity_indicators.csv")
rows = []
for hs in ["HS8", "HS3", "HS2", "HS1", "HS4", "HS5"]:
    d = pd.read_csv(f"data/hs_series/{hs}_injection.csv", parse_dates=["time_utc"])
    t0 = d.time_utc[d.flow_Lmin.gt(1.0).idxmax()]                              # first injection (Q > 1 L/min)
    c = cat[cat.hs == hs].copy(); c["t"] = (pd.to_datetime(c.time_utc) - t0).dt.total_seconds()
    c = c[c.t > 0]; p0 = P.loc[hs, ["x", "y", "z"]].values.astype(float); r = np.linalg.norm(c[["x", "y", "z"]].values - p0, axis=1)
    Dev = r**2/(4*np.pi*c.t.values)                                              # diffusivity each event would need
    Dfront = {q: np.percentile(Dev, q) for q in (90, 95, 99)}                   # front enclosing q% of events
    iv = P.loc[hs, "interval"]; L = o[(o.source == iv) | (o.obs == iv)]
    Dpre, Dpost = L[L.phase == "pre"].D_theis, L[L.phase == "post"].D_theis
    rows.append(dict(hs=hs, zone=P.loc[hs, "zone"], interval=iv, n_events=len(c), t_first_event_min=c.t.min()/60, r90_m=np.percentile(r, 90),
                     D_seis_90=Dfront[90], D_seis_95=Dfront[95], D_seis_99=Dfront[99],
                     n_links_pre=len(Dpre), D_cri_pre_med=Dpre.median(), n_links_post=len(Dpost), D_cri_post_med=Dpost.median()))
T = pd.DataFrame(rows).set_index("hs"); T.to_csv("data/seismic_front_vs_cri.csv")
pd.set_option("display.width", 220); print(T.round(4).to_string())
print("\nlog10 ratios (seismic front 95% / cross-hole):")
print(pd.DataFrame({"vs_pre": np.log10(T.D_seis_95/T.D_cri_pre_med), "vs_post": np.log10(T.D_seis_95/T.D_cri_post_med)}).round(2))
