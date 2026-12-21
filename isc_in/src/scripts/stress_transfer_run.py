import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gts_faults import faults, plane
from stress_transfer import stress, patch, unit
F = {k: plane(P) for k, P in faults().items()}           # (centre, normal, dd, dip)
NRM = {k: v[1] for k, v in F.items()}
HS = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
SLIP = {"HS2": 0.98e-3, "HS4": 1.1e-3, "HS5": 0.1e-3, "HS3": 1.25e-3, "HS8": 0.5e-3, "HS1": 0.75e-3}   # Table 1 mid-range; HS5 <0.2 mm (GRL 2020)
SLIPDIR = unit(262, 2)                                    # right-lateral, E-W (Krietsch Table/§4.1: 261/02, 264/01, 286/04)
M = pd.read_csv("data/interval_midpoints.csv", index_col=0)
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); A["sig"] = A.dlogk.abs() >= 2*A.se_d
STRUCT = {"prp1p1": ["S1.2", "S1.3"], "prp1p2": ["S3.2"], "prp1p3": ["S3.1"], "prp2p1": ["S1.3"], "prp2p2": ["S3.1", "S3.2"],
          "prp3p1": ["S1.1", "S1.2"], "prp3p2": ["S3.1", "S3.2"], "inj2p2": ["S1.1"], "inj2p3": ["S3.2"], "inj2p5": ["S3.1"]}
def run(a, slip_scale=1.0, dir_az=262):
    src, Mt = [], []
    for hs, r in HS.iterrows():
        n = NRM[r.zone]; d = unit(dir_az, 2); d = d - (d @ n)*n
        P, Mm = patch(r[["x", "y", "z"]].values.astype(float), n, d, SLIP[hs]*slip_scale, a); src.append(P); Mt.append(Mm)
    src, Mt = np.vstack(src), np.vstack(Mt)
    rows = []
    for iv, zs in STRUCT.items():
        X = M.loc[iv, ["x", "y", "z"]].values.astype(float)[None]
        dmin = np.linalg.norm(src - X, axis=1).min()
        S = stress(X, src, Mt)[0]
        sn = np.mean([NRM[z] @ S @ NRM[z] for z in zs])/1e6
        rows.append(dict(interval=iv, structures="+".join(zs), dsn_MPa=sn, dmin_patch_m=dmin, db_um=A.loc[iv, "db_um"], sig=A.loc[iv, "sig"]))
    return pd.DataFrame(rows).set_index("interval")
if __name__ == "__main__":
    pd.set_option("display.width", 200)
    res = {}
    for a in (2.0, 3.0, 5.0, 8.0):
        R = run(a); res[a] = R
        S = R[R.sig]; agree = (np.sign(S.dsn_MPa) == np.sign(S.db_um)).sum()
        print(f"\npatch radius a = {a} m   sign agreement on significant intervals: {agree}/{len(S)}")
        print(R.round(3).to_string())
    out = pd.concat({f"a{int(a)}": r.dsn_MPa for a, r in res.items()}, axis=1).join(res[5.0][["structures", "dmin_patch_m", "db_um", "sig"]])
    out.to_csv("data/stress_transfer_dsn.csv"); print(out.round(3))
