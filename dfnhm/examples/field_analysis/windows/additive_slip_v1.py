"""Added hydraulic aperture vs measured slip per Grimsel stimulation interval (DESCRIPTIVE, 27 Dec 2026).
db: out/additive_model_v1.json (refit and original). Slip: Krietsch (2020) thesis Table 6.1 (data/villiger2020/hs_krietsch_table6_1.csv),
ranges; HS5 (S3.2, inj1p3) slip 'unclear' -> excluded. Effective hydraulic dilation angle psi_h = atan(db/U), U = range midpoint and ends.
usage: python3 -I additive_slip_v1.py -> out/additive_slip_v1.json"""
import os, json, numpy as np, pandas as pd
from scipy import stats
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTF = os.path.join(EX, "out", "additive_slip_v1.json"); assert not os.path.exists(OUTF)
A = json.load(open(os.path.join(EX, "out", "additive_model_v1.json")))["grimsel"]
K = pd.read_csv(os.path.join(ROOT, "data", "villiger2020", "hs_krietsch_table6_1.csv"), comment="#").set_index("target")
IV = {"S1.2": "inj1p1", "S1.1": "inj1p2", "S3.2": "inj1p3", "S3.1": "inj1p4", "S1.0": "inj1p5", "S1.3": "inj2p1"}
rows = {}
for patch, iv in IV.items():
    s = str(K.loc[patch, "slip_mm"]); i = A["intervals"].index(iv)
    lo, hi = (float(x) for x in s.split("-")) if "-" in s else (np.nan, np.nan)
    r = {"hs": K.loc[patch, "experiment"], "patch": patch, "slip_lo_mm": lo, "slip_hi_mm": hi, "slip_mid_mm": (lo + hi)/2 if lo == lo else None}
    for k in ("refit", "original"):
        db = A[k]["db_um"][i]; r[f"db_{k}_um"] = db
        if lo == lo:
            r[f"psi_h_{k}_deg"] = [round(float(np.degrees(np.arctan(db*1e-3/u))), 2) for u in (hi, (lo + hi)/2, lo)]
    rows[iv] = r
ok = [v for v in rows.values() if v["slip_mid_mm"] is not None]
out = {"rows": rows}
for k in ("refit", "original"):
    x = [v["slip_mid_mm"] for v in ok]; y = [v[f"db_{k}_um"] for v in ok]; rho = stats.spearmanr(x, y)
    out[f"spearman_db_vs_slip_{k}"] = [round(float(rho.correlation), 2), round(float(rho.pvalue), 2)]
    out[f"psi_h_mid_range_{k}"] = [min(v[f"psi_h_{k}_deg"][1] for v in ok), max(v[f"psi_h_{k}_deg"][1] for v in ok)]
json.dump(out, open(OUTF, "x"), indent=1)
for iv, v in rows.items(): print(iv, v)
print({k: v for k, v in out.items() if k != "rows"})
