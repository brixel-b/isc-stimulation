"""DESCRIPTIVE, post hoc (26 Dec 2026): check 1 of deform_prereg.md did not control for distance to the stimulated intervals; bridges lie
near those intervals and strain decays with distance, so the pre-registered rho is confounded. Here: partial Spearman of |d_eps|max vs
distance to the nearest bridge, controlling the 3D distance from the sensor to the nearest of the six stimulated intervals (ranks
residualised by least squares). Reads out/deform_v1; writes out/deform_v1_partial.json. Not a pre-registered test."""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTF = os.path.join(EX, "out", "deform_v1_partial.json"); assert not os.path.exists(OUTF)
from scipy.stats import rankdata, spearmanr
SEN = pd.read_csv(os.path.join(EX, "out", "deform_v1", "sensors.csv")); R = pd.read_csv(os.path.join(EX, "out", "deform_v1", "residual.csv"))
M = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "interval_midpoints.csv"), index_col=0); H = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "hs_injection.csv"))
G = json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json"))); c0 = np.array(G["c0"]); Vt = np.array(G["Vt"])
X = SEN[["x", "y", "z"]].values; P3 = (X - c0) @ Vt.T; site2d = np.c_[P3[:, 1], -P3[:, 0]]; near = np.abs(P3[:, 2]) <= 3.0
INJ = M.loc[H.interval, ["x", "y", "z"]].values.astype(float); dinj = np.min(np.linalg.norm(X[:, None, :] - INJ[None], axis=2), axis=1)
amax = R[R.kept].assign(a=lambda d: d.d_eps.abs()).groupby("sensor").a.max().reindex(SEN.sensor).values
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
import p2n_core as C
from scipy.spatial import cKDTree
I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); out = {}
def resid(y, x): A = np.c_[np.ones(len(x)), x]; b, *_ = np.linalg.lstsq(A, y, rcond=None); return y - A @ b
for sd in [27, 59, 87, 194, 199, 202, 218, 231, 247]:
    Mo = C.Model(I, sd); Z = Mo.fw.Z; net = Mo.fw.m.net; Xn = np.asarray(net.nodes); ivs = [k for k in G["intervals"] if k in Z.XY]
    sh = np.mean([np.array(Z.XY[k]) - np.array(G["intervals"][k]) for k in ivs], axis=0)
    z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{sd}.npz")); br = (np.abs(z["b_K9o"] - z["b_pre"]) > 1e-12) & ~z["bh"].astype(bool)
    mid = 0.5 * (Xn[net.seg_i] + Xn[net.seg_j]); dbr = cKDTree(mid[br]).query(site2d[near] + sh)[0]; a = amax[near]; di = dinj[near]; ok = np.isfinite(a)
    ra, rb, rc = rankdata(a[ok]), rankdata(dbr[ok]), rankdata(di[ok])
    out[str(sd)] = dict(rho_raw=float(spearmanr(a[ok], dbr[ok])[0]), rho_strain_dinj=float(spearmanr(a[ok], di[ok])[0]), rho_dbr_dinj=float(spearmanr(dbr[ok], di[ok])[0]),
                        partial=float(np.corrcoef(resid(ra, rc), resid(rb, rc))[0, 1]), n=int(ok.sum()))
pp = np.array([v["partial"] for v in out.values()]); out["summary"] = dict(median_partial=float(np.median(pp)), n_neg=int((pp < 0).sum()), n_le_m03=int((pp <= -0.3).sum()))
json.dump(out, open(OUTF, "x"), indent=1); print({k: {q: round(w, 2) for q, w in v.items()} for k, v in out.items()})
