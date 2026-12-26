"""Ye & Ghassemi (2018, JGR Solid Earth 123, 9009-9032) Table 2 in the additive-aperture frame (DESCRIPTIVE).
Hydraulic apertures a_h (um) at each injection-pressure hold, loading (before slip) and unloading (after slip), Sierra White granite,
~50 mm cores, sigma3 = 30 MPa, Po = 5 MPa. Retained added aperture db(P) = a_h(unload, P) - a_h(load, P) at the same injection
pressure P (8-24 MPa). NB: at the same P the effective normal stress is LOWER after slip (differential-stress drop), so db(P) mixes shear
dilation and stress relief; for SW-S3 and SW-S4 the loading and unloading branches overlap in effective normal stress and a
same-stress comparison is also given. T = rho g a^3/(12 mu), mu = 1.002e-3 Pa s (paper). Gain G = 3 log10(a_unload/a_load).
Values typed from the paper's Table 2 (uploaded PDF, read 26 Dec 2026). usage: python3 -I additive_ye_v1.py -> out/additive_ye_v1.json"""
import os, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
OUTF = os.path.join(EX, "out", "additive_ye_v1.json"); assert not os.path.exists(OUTF)
P = [8, 12, 16, 20, 24]
T = {  # a_h load at P, a_h unload at P (um); sigma'n load, unload (MPa); JRC; residual dn, ds after test (mm)
 "SW-T1": dict(al=[1.63, 1.59, 1.62, 1.66, 1.72], au=[3.36, 3.40, 3.49, 3.61, 3.81], sl=[65.47, 63.35, 61.27, 59.14, 56.94], su=[41.14, 39.22, 37.29, 35.35, 33.45], jrc=15.32, dn=0.113, ds=0.521),
 "SW-T2": dict(al=[2.11, 2.13, 2.16, 2.31, 2.69], au=[4.21, 4.24, 4.30, 4.39, 4.54], sl=[66.74, 64.53, 62.37, 60.19, 57.88], su=[39.14, 37.18, 35.23, 33.23, 31.26], jrc=14.63, dn=0.130, ds=0.552),
 "SW-S3": dict(al=[1.22, 1.21, 1.20, 1.26, 1.25], au=[1.64, 1.66, 1.68, 1.72, 1.81], sl=[31.65, 29.58, 27.53, 25.48, 23.42], su=[24.79, 22.86, 21.01, 19.14, 17.27], jrc=1.96, dn=0.041, ds=0.073),
 "SW-S4": dict(al=[0.74, 0.75, 0.79, 0.83, 0.90], au=[0.74, 0.77, 0.81, 0.85, 0.94], sl=[30.75, 28.73, 26.51, 22.92, 19.25], su=[24.81, 22.82, 20.89, 19.00, 17.13], jrc=1.19, dn=0.032, ds=0.079)}
RG, MU = 9810.0, 1.002e-3
out = {"source": "Ye & Ghassemi 2018 Table 2", "P_MPa": P, "samples": {}}
for s, d in T.items():
    al, au = np.array(d["al"]), np.array(d["au"]); db = au - al
    same = None
    if s in ("SW-S3", "SW-S4"):   # same-stress pairs: unloading point nearest in sigma'n to the stick-stage loading point at P = 24 (S3) / 20 (S4)
        il = 4 if s == "SW-S3" else 3; iu = int(np.argmin(np.abs(np.array(d["su"]) - d["sl"][il])))
        same = {"load_P": P[il], "load_sn": d["sl"][il], "unload_P": P[iu], "unload_sn": d["su"][iu], "db_um": round(float(au[iu] - al[il]), 2)}
    logT0 = float(np.log10(RG*(al[0]*1e-6)**3/(12*MU)))
    out["samples"][s] = {"JRC": d["jrc"], "b0_um_at8": float(al[0]), "logT0_at8": round(logT0, 2), "db_um_byP": np.round(db, 2).tolist(),
        "G_at8": round(float(3*np.log10(au[0]/al[0])), 2), "G_byP": np.round(3*np.log10(au/al), 2).tolist(), "sn_drop_at_same_P_MPa": round(float(d["sl"][0] - d["su"][0]), 1),
        "residual_dn_um": d["dn"]*1000, "residual_ds_um": d["ds"]*1000, "db_over_dn": round(float(db[0]/(d["dn"]*1000)), 4),
        "hydraulic_dilation_angle_deg": round(float(np.degrees(np.arctan(db[0]/(d["ds"]*1000)))), 3),
        "mechanical_dilation_angle_deg": round(float(np.degrees(np.arctan(d["dn"]/d["ds"]))), 1), "same_stress": same}
json.dump(out, open(OUTF, "x"), indent=1)
for s, r in out["samples"].items(): print(s, r)
