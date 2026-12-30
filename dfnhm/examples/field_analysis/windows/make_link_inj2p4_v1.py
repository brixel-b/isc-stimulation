"""make_link_inj2p4_v1 (30 Dec 2026; v16u9, Bernard 08:46-08:49): the S3.1-S3.2 linking fracture logged in inj2p4 as a LINK_FILE for
sitesec_v17. INJ2 pick 23.14 m, dip direction/dip 058/53 (field_analysis/gen_v15/out/picks_projected.csv); position from the INJ2.P4
interval ends (data/ISC_interval_coordinates.csv, linear in depth); trace = intersection of the fracture plane with the section plane
(dfnhm/field/site_geom.json, x = E, y = N, z = up). Ends on the model S3.2 and S3.1 traces (site_geom faults), extended by EPS = 0.02 m past
each so that the network builder finds both intersections (stubs of 0.02 m >= L_MIN 0.01 m). Coordinates in the site_geom section frame.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B make_link_inj2p4_v1.py -> out/link_inj2p4_v1.json"""
import os, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTF = os.path.join(EX, "out", "link_inj2p4_v1.json"); assert not os.path.exists(OUTF)
G = json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json"), encoding="utf-8")); c0 = np.array(G["c0"]); V = np.array(G["Vt"])
IC = pd.read_csv(os.path.join(ROOT, "data", "ISC_interval_coordinates.csv"), encoding="utf-8").set_index("interval").loc["INJ2.P4"]
PK = pd.read_csv(os.path.join(ROOT, "field_analysis", "gen_v15", "out", "picks_projected.csv"), encoding="utf-8")
pk = PK[(PK.bh == "INJ2") & (abs(PK.depth - 23.14) < 1e-6)].iloc[0]; assert pk.type == "Fracture"
top = np.array([IC.x_top, IC.y_top, IC.z_top]); bot = np.array([IC.x_bot, IC.y_bot, IC.z_bot]); z0, z1 = float(IC.top_m), float(IC.bottom_m)
P3 = top + (pk.depth - z0) / (z1 - z0) * (bot - top)
P2 = lambda P: np.array([(P - c0) @ V[1], -(P - c0) @ V[0]]); D2 = lambda d: np.array([d @ V[1], -d @ V[0]])
dd, dip = np.radians(pk.dd), np.radians(pk.dip); n = np.array([np.sin(dip) * np.sin(dd), np.sin(dip) * np.cos(dd), np.cos(dip)])
t = D2(np.cross(n, V[2])); t /= np.linalg.norm(t); p = P2(P3)
s = {k: float(np.linalg.solve(np.c_[t, -np.array(G["faults"][k]["t"])], np.array(G["faults"][k]["c"]) - p)[0]) for k in ("S3.1", "S3.2")}
EPS = 0.02; sa, sb = sorted(s.values()); a, b = p + (sa - EPS) * t, p + (sb + EPS) * t
rec = dict(source="INJ2 23.14 m, 058/53 (picks_projected.csv); Bernard 30 Dec 08:46", s_along_trace=s, eps_m=EPS, length_m=float(np.hypot(*(b - a))),
           pieces=[dict(name="link_inj2p4", xy=[float(a[0]), float(a[1]), float(b[0]), float(b[1])], pop="damage", logT=-8.0)])
json.dump(rec, open(OUTF, "x", encoding="utf-8"), indent=1); print(json.dumps(rec, indent=1))
