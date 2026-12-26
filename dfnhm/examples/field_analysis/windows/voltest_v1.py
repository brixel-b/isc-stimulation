"""Volume test of the added aperture (voltest_prereg.md). usage: python3 -I voltest_v1.py -> out/voltest_v1.json"""
import os, glob, json, numpy as np, pandas as pd
from scipy.spatial import ConvexHull
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTF = os.path.join(EX, "out", "voltest_v1.json"); assert not os.path.exists(OUTF)
D = os.path.join(ROOT, "isc_in", "src", "data")
H = pd.read_csv(os.path.join(D, "hs_injection.csv")).set_index("hs"); C = pd.read_csv(os.path.join(D, "seismic_catalogue_viewer.csv"))
A1 = json.load(open(os.path.join(EX, "out", "additive_model_v1.json")))["grimsel"]
db_pulse = {k: dict(zip(A1["intervals"], A1[k]["db_um"])) for k in ("original", "refit")}
sdb_pulse = {k: dict(zip(A1["intervals"], A1[k]["sdb_um"])) for k in ("original", "refit")}
out = {"note": "descriptive consistency check; db_vol is an upper bound", "hs": {}}
for f in sorted(glob.glob("/tmp/hs_x/HS*/HS*/Injection_protocol/*inj.dat")):
    hs = os.path.basename(os.path.dirname(os.path.dirname(f))); d = pd.read_csv(f)
    t = (d.time_datenum.values - d.time_datenum.values[0])*1440.0; q = d.cleaned_flow_lpm.values; dt = np.diff(t, prepend=t[0])
    vin = float((np.clip(q, 0, None)*dt).sum()); vvent = float(-(np.clip(q, None, 0)*dt).sum()); vret = vin - vvent
    E = C[C.hs == hs][["x", "y", "z"]].values; ne = len(E); X = E - E.mean(0)
    w, V = np.linalg.eigh(np.cov(X.T)); s = np.sqrt(w[::-1]); V = V[:, ::-1]          # s1 >= s2 >= s3
    A_ell = float(np.pi*(2*s[0])*(2*s[1])); P2 = X @ V[:, :2]; A_hull = float(ConvexHull(P2).volume)
    V_ell = float(4/3*np.pi*(2*s[0])*(2*s[1])*(2*s[2]))
    iv = H.loc[hs, "interval"]; n = int(H.loc[hs, "n_fractures"])
    r = {"interval": iv, "n_events": int(ne), "V_inj_L": round(vin, 0), "V_vent_L": round(vvent, 0), "V_ret_L": round(vret, 0),
         "sigma_m": [round(float(x), 2) for x in s], "A_ell_m2": round(A_ell, 1), "A_hull_m2": round(A_hull, 1), "V_ell_m3": round(V_ell, 1),
         "n_logged": n, "end_P_MPa": round(float(d.Injection_Pressure_MPa.values[-1]), 2)}
    for lab, A in (("ell", A_ell), ("hull", A_hull)):
        for nn, nl in ((n, "nlog"), (1, "n1")):
            r[f"db_vol_um_{lab}_{nl}"] = round(vret*1e-3/(nn*A)*1e6, 1)
    r["db_pulse_um"] = {k: db_pulse[k][iv] for k in db_pulse}; r["sdb_pulse_um"] = {k: sdb_pulse[k][iv] for k in sdb_pulse}
    r["RFR_obs"] = round(V_ell/(vret*1e-3), 0)
    r["ratio_pulse_over_vol_refit"] = round(db_pulse["refit"][iv]/r["db_vol_um_ell_nlog"], 3)
    r["ratio_pulse_over_vol_orig"] = round(db_pulse["original"][iv]/r["db_vol_um_ell_nlog"], 3)
    out["hs"][hs] = r
ok = [h for h, r in out["hs"].items() if r["n_events"] >= 30]
def verdict(key):
    rat = [out["hs"][h][key] for h in ok]
    if all(x <= 1 for x in rat): return "CONSISTENT"
    if sum(x > 2 for x in rat) >= 2: return "INCONSISTENT"
    return "MIXED"
out["verdict_refit"] = verdict("ratio_pulse_over_vol_refit"); out["verdict_original"] = verdict("ratio_pulse_over_vol_orig"); out["hs_used"] = ok
json.dump(out, open(OUTF, "x"), indent=1)
for h, r in out["hs"].items():
    print(h, r["interval"], r["n_events"], "Vret", r["V_ret_L"], "A_ell", r["A_ell_m2"], "A_hull", r["A_hull_m2"], "n", r["n_logged"], "dbvol(ell,nlog)", r["db_vol_um_ell_nlog"],
          "(ell,n1)", r["db_vol_um_ell_n1"], "(hull,nlog)", r["db_vol_um_hull_nlog"], "pulse", r["db_pulse_um"], "RFR", r["RFR_obs"], "endP", r["end_P_MPa"])
print(out["verdict_refit"], out["verdict_original"])
