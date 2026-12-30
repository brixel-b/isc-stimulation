"""hs_fbg_v2 (31 Dec 2026, DESCRIPTIVE; rules hs_constraints_amend1.md, committed before running): FBG strain during HS5 at the
sensors nearest PRP1-2 and PRP2-2, using the borehole geometry supplied by Bernard (isc_in/src/data/borehole_geometry_v1).
Reads only frozen hs_fbg_v1 outputs. usage (from the repository root or anywhere): python3 -I -B hs_fbg_v2.py
-> out/hs_fbg_v2/sensor_positions.csv, nearest.csv, summary.json"""
import os, json, hashlib, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.dirname(os.path.dirname(EX))
IN = os.path.join(EX, "out", "hs_fbg_v1"); OUT = os.path.join(EX, "out", "hs_fbg_v2"); GEO = os.path.join(ROOT, "isc_in", "src", "data")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()[:12]
B = pd.read_csv(os.path.join(GEO, "borehole_geometry_v1", "FBS.txt"), sep=r"[\s,]+", engine="python", header=None,
                names=["E", "N", "Z", "L", "D", "az", "grad"]); B.index = [1, 2, 3]
O = np.array([667400.0, 158800.0, 1700.0])   # viewer frame of interval_midpoints.csv (checked: amendment 1)
M = pd.read_csv(os.path.join(GEO, "interval_midpoints.csv"), index_col=0, encoding="utf-8")
H = pd.read_csv(os.path.join(GEO, "hs_injection_points.csv"), encoding="utf-8").set_index("hs")
tgt = {"prp1p2": M.loc["prp1p2", ["x", "y", "z"]].values.astype(float), "prp2p2": M.loc["prp2p2", ["x", "y", "z"]].values.astype(float),
       "inj1p3_HS5": H.loc["HS5", ["x", "y", "z"]].values.astype(float)}
assert H.loc["HS5", "interval"] == "inj1p3"
S = pd.read_csv(os.path.join(IN, "sensors.csv"), encoding="utf-8"); Z = np.load(os.path.join(IN, "traces.npz"))
summ1 = json.load(open(os.path.join(IN, "summary.json"), encoding="utf-8"))
rows = []
for _, r in S.iterrows():
    b = B.loc[int(r.fbs)]; a, g = np.radians(b.az), np.radians(b.grad)
    p = np.array([b.E, b.N, b.Z]) - O + float(r.depth_m) * np.array([np.cos(g) * np.sin(a), np.cos(g) * np.cos(a), np.sin(g)])
    k = f"FBS{int(r.fbs)}_{int(r.sensor)}"; t = Z[f"FBS{int(r.fbs)}_t"]; c = Z[k]
    late = t >= t.max() - 30; off = float(np.nanmedian(c[late]))
    d = {f"dist_{n}_m": round(float(np.linalg.norm(p - q)), 2) for n, q in tgt.items()}
    rows.append(dict(fbs=int(r.fbs), sensor=int(r.sensor), depth_m=float(r.depth_m), x=round(p[0], 3), y=round(p[1], 3), z=round(p[2], 3), **d,
                     onset_min=r.onset_min, max_change=r.max_change, noise=r.noise, offset_last30min=off,
                     late_window_min=[float(t.max() - 30), float(t.max())]))
P = pd.DataFrame(rows); P.drop(columns="late_window_min").to_csv(os.path.join(OUT, "sensor_positions.csv"), index=False, encoding="utf-8")
near = []
for o in ("prp1p2", "prp2p2"):
    q = P.sort_values([f"dist_{o}_m", "fbs", "sensor"]).head(3).copy(); q.insert(0, "interval", o); q["prp_onset_min"] = summ1["prp_onsets_min"][o]["onset_min"]
    near.append(q)
N = pd.concat(near); N.drop(columns="late_window_min").to_csv(os.path.join(OUT, "nearest.csv"), index=False, encoding="utf-8")
cols = ["interval", "fbs", "sensor", "depth_m", "dist_prp1p2_m", "dist_prp2p2_m", "dist_inj1p3_HS5_m", "onset_min", "prp_onset_min", "max_change", "offset_last30min"]
print(N[cols].to_string(index=False))
print("\nall sensors: distance to INJ1-3 range %.1f-%.1f m" % (P.dist_inj1p3_HS5_m.min(), P.dist_inj1p3_HS5_m.max()))
print(P.sort_values("dist_inj1p3_HS5_m")[["fbs", "sensor", "dist_inj1p3_HS5_m", "max_change", "offset_last30min", "onset_min"]].head(10).to_string(index=False))
json.dump(dict(kind="DESCRIPTIVE", rules="hs_constraints_amend1.md", inputs_sha256_12={f: sha(os.path.join(IN, f)) for f in ("sensors.csv", "traces.npz", "summary.json")},
               geometry_sha256_12=sha(os.path.join(GEO, "borehole_geometry_v1", "FBS.txt")), frame_origin=O.tolist(), late_window_min=rows[0]["late_window_min"],
               nearest=N[cols].to_dict("records")), open(os.path.join(OUT, "summary.json"), "w", encoding="utf-8"), indent=1, default=float)
