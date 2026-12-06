"""Pre-registered 6 Dec 2026 (log rev 284): deformation and seismic indicators per stimulation vs the v9 stepwise path."""
import sys, glob, re, pickle, numpy as np, pandas as pd, h5py, warnings; warnings.filterwarnings("ignore")
from scipy.stats import spearmanr
sys.path.insert(0, "/home/claude/audited/dfnhm/examples"); import os; os.chdir("/home/claude/audited/dfnhm/examples"); import analyse_v7 as V
SRC = "/tmp/hs_x"; D = "/home/claude/isc_in/src/data"; O = V.ORDER
M = pd.read_csv(f"{D}/interval_midpoints.csv", index_col=0); H = pd.read_csv(f"{D}/hs_injection_points.csv").set_index("hs")
A = pd.read_csv(f"{D}/aperture_all_intervals.csv", index_col=0); B = pd.read_csv("/home/claude/audited/figures_out/shutin_backflow.csv").set_index("hs")
cat = pd.read_csv(f"{D}/seismic_catalogue_viewer.csv").dropna(subset=["MA"])
X = {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, "rb")) for f in glob.glob("out/concept_campaign/site_v9_test_parts/patch_[0-9]*.pkl")}
s = sorted(X); U = V.U
Dm = np.array([[0] + [np.nanmean(V.arr(X, [sd], h, 1)[0, U]) for h in O] for sd in s]); Sm = np.array([[0] + [np.nanmean(V.arr(X, [sd], h, 2)[0, U]) for h in O] for sd in s])
stepD, stepS = np.median(np.diff(Dm, axis=1), 0), -np.median(np.diff(Sm, axis=1), 0)
WIN = {}
for hs in O:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0], usecols=["time_datenum"]); WIN[hs] = (d.time_datenum.iloc[0], d.time_datenum.iloc[-1])
FB = {}
for b in (1, 2, 3):
    with h5py.File(f"{SRC}/HS4/HS4/FBG_strain_data/FBG_FBS{b}_strain_all_experiments.mat", "r") as h: FB[b] = (h["time"][:, 0], h[f"STRAIN{b}"][:])
pairs = [k for k, u in zip(V.K, U) if u]
def segdist(P, a, b):
    v = b - a; t = np.clip((P - a) @ v / (v @ v), 0, 1); return np.linalg.norm(P - (a + t[:, None]*v), axis=1)
rows = []
for j, hs in enumerate(O):
    a_, b_ = WIN[hs]; pk, rs = [], []
    for b in (1, 2, 3):
        tt, Sg = FB[b]; m = (tt >= a_) & (tt <= b_); sm = pd.DataFrame(Sg[m]).rolling(31, center=True, min_periods=1).median().values; t_ = tt[m]
        base = np.nanmedian(sm[t_ < t_[0] + 120/86400], 0); dd = sm - base
        pk += list(np.nanmax(np.abs(dd), 0)); rs += list(np.nanmedian(dd[t_ > t_[-1] - 120/86400], 0))
    pk, rs = np.array(pk), np.array(rs); act = np.isfinite(pk) & np.isfinite(rs) & (pk > 20)
    irr = np.abs(rs[act]) / pk[act]
    E = cat[cat.hs == hs]; P = E[["x", "y", "z"]].values.astype(float); xi = H.loc[hs, ["x", "y", "z"]].values.astype(float); dist = np.linalg.norm(P - xi, axis=1)
    M0 = 10**(1.5*E.MA.values + 9.1)
    reach = [k for k in pairs if (segdist(P, M.loc[k[0]].values.astype(float), M.loc[k[1]].values.astype(float)) <= 3).sum() >= 5]
    prp = [iv for iv in M.index if iv.startswith("prp") and (np.linalg.norm(P - M.loc[iv].values.astype(float), axis=1) <= 3).sum() >= 5]
    rows.append(dict(hs=hs, stepD=stepD[j], stepS_neg=stepS[j], dlogk=A.loc[H.loc[hs, "interval"], "dlogk"], vented_pct=100*B.loc[hs, "f_inj"],
                     fbg_active=int(act.sum()), fbg_irrev_med=np.median(irr) if act.any() else np.nan, fbg_recov_med=1 - np.median(irr) if act.any() else np.nan, fbg_peak_max=np.nanmax(pk),
                     n_events=len(E), sumM0=M0.sum(), Mmax=E.MA.max(), R50=np.median(dist), R90=np.percentile(dist, 90),
                     pairs_reached=len(reach), hs8pairs_reached=",".join(k[0] + "-" + k[1] for k in reach if "inj1p5" in k), prp_reached=len(prp)))
R = pd.DataFrame(rows).set_index("hs"); R.to_csv("/home/claude/audited/figures_out/indicators_vs_path.csv")
pd.set_option("display.width", 250); print(R.round(3).to_string())
print("\nSpearman with v9 dlogD step / -dlogS step (n = 6, descriptive); rank of HS8 (1 = highest):")
for c in ["fbg_active", "fbg_irrev_med", "fbg_peak_max", "n_events", "sumM0", "Mmax", "R50", "R90", "pairs_reached", "prp_reached", "dlogk", "vented_pct"]:
    v = R[c].astype(float); r1 = spearmanr(v, R.stepD)[0]; r2 = spearmanr(v, R.stepS_neg)[0]; rk = int(v.rank(ascending=False)["HS8"])
    print(f"  {c:14s} rho_D {r1:+.2f}  rho_S {r2:+.2f}  HS8 rank {rk}")
