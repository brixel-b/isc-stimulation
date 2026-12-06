"""Pre-registered 6 Dec 2026 (log rev 288): distance-normalised peak FBG strain per stimulation."""
import sys, os, glob, numpy as np, pandas as pd, h5py, warnings; warnings.filterwarnings("ignore")
from scipy.stats import spearmanr
sys.path.insert(0, "/home/claude/isc_in/src/scripts"); os.chdir("/home/claude/isc_in/src"); from gts_geom import load
SRC = "/tmp/hs_x"; O = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
H = pd.read_csv("data/hs_injection_points.csv").set_index("hs"); I = pd.read_csv("/home/claude/audited/figures_out/indicators_vs_path.csv").set_index("hs")
bh, _, _ = load()
WIN = {hs: tuple(pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0], usecols=["time_datenum"]).time_datenum.iloc[[0, -1]]) for hs in O}
rows = []
for b in (1, 2, 3):
    with h5py.File(f"{SRC}/HS4/HS4/FBG_strain_data/FBG_FBS{b}_strain_all_experiments.mat", "r") as h: tt = h["time"][:, 0]; Sg = h[f"STRAIN{b}"][:]; DD = h[f"DD{b}"][:, 0]
    P = bh[f"FBS{b}"]; sb = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; XS = np.array([[np.interp(d, sb, P[:, k]) for k in range(3)] for d in DD])
    for hs in O:
        a_, b_ = WIN[hs]; m = (tt >= a_) & (tt <= b_); sm = pd.DataFrame(Sg[m]).rolling(31, center=True, min_periods=1).median().values; t_ = tt[m]
        dd = sm - np.nanmedian(sm[t_ < t_[0] + 120/86400], 0); pk = np.nanmax(np.abs(dd), 0); r = np.linalg.norm(XS - H.loc[hs, ["x", "y", "z"]].values.astype(float), axis=1)
        rows += [dict(hs=hs, fbs=b, j=j, r=r[j], peak=pk[j]) for j in range(len(pk))]
T = pd.DataFrame(rows).dropna(); T.to_csv("/home/claude/audited/figures_out/strain_per_sensor.csv", index=False)
A = T[T.peak > 20]; b_, a_ = np.polyfit(np.log10(A.r), np.log10(A.peak), 1)
print(f"fit: log10 peak = {a_:.2f} {b_:+.2f} log10 r  (n active = {len(A)}; r range {A.r.min():.1f}-{A.r.max():.1f} m)")
T["N1"] = T.peak / (10**a_ * T.r**b_); T["N2_1"] = T.peak * (T.r/5); T["N2_3"] = T.peak * (T.r/5)**3
R = pd.DataFrame({"peak_max": T.groupby("hs").peak.max(), "N1_max": T.groupby("hs").N1.max(), "N1_med_active": T[T.peak > 20].groupby("hs").N1.median(),
                  "N2_n1_max": T.groupby("hs").N2_1.max(), "N2_n3_max": T.groupby("hs").N2_3.max()}).loc[O]
R["stepD"] = I.stepD; R.to_csv("/home/claude/audited/figures_out/strain_norm.csv"); print(R.round(3).to_string())
for c in R.columns[:-1]: print(f"{c:14s} rho {spearmanr(R[c], R.stepD, nan_policy='omit')[0]:+.2f}  HS8 rank {int(R[c].rank(ascending=False)['HS8'])}")
