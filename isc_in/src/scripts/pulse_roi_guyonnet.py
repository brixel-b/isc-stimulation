"""Guyonnet et al. (1993) radius of investigation for each pulse test (as coded in Hytool csl_rpt), using each test's own T (wellbore-storage
fit, logT_wb), measured Cs, borehole radius (INJ 0.074 m, PRP 0.065 m), assumed S, and the test duration (last record of the pulse file).
Compares the scale trend with the volume-balance radius and checks coupling with k."""
import numpy as np, pandas as pd, os
from scipy import stats
P = pd.read_csv("data/refit_pulse_tests.csv"); P = P[P.use == True].copy()
def dur(row):
    for d in ("data/pre_pt", "data/post_pt"):
        f = os.path.join(d, row.file)
        if os.path.exists(f):
            a = pd.read_csv(f, header=None, sep=None, engine="python"); return float(pd.to_numeric(a.iloc[:, 0], errors="coerce").dropna().iloc[-1])
    return np.nan
P["t_end"] = P.apply(dur, axis=1); P["rw"] = np.where(P.interval.str.startswith("inj"), 0.074, 0.065)
def roi(T, S, Cs, rw, t):
    rc2 = Cs/np.pi; cd = rc2/(2*rw**2*S); t0 = rc2/(2*T); tdl = cd*t/t0; x = tdl**0.462/cd**0.495
    return np.where(x < 2.5, rw*3.54*tdl**0.462, rw*8.37*cd**0.495)
for lab, S in (("S4", 1e-4), ("S5", 1e-5), ("S6", 1e-6)): P["rg_" + lab] = roi(10**P.logT_wb, S, P.Cs, P.rw, P.t_end)
R = pd.read_csv("data/radius_of_investigation.csv"); P = P.merge(R[["test", "V", "r_S5"]], on="test", how="left")
P[["test", "interval", "campaign", "t_end", "rw", "Cs", "logT_wb", "logk", "rg_S4", "rg_S5", "rg_S6", "r_S5"]].to_csv("data/pulse_roi_guyonnet.csv", index=False)
print("missing durations:", P.t_end.isna().sum()); print(P.groupby("campaign")[["t_end", "rg_S5", "r_S5"]].median().round(2))
for col in ("rg_S4", "rg_S5", "rg_S6"):
    out = []
    for ph in ("pre", "post"):
        d = P[P.campaign == ph].dropna(subset=[col]); f = stats.linregress(np.log10(d[col]), d.logk); s = stats.spearmanr(d[col], d.logk)
        out.append(f"{ph}: slope {f.slope:+.2f} ± {1.96*f.stderr:.2f} (p={f.pvalue:.3f}), rho {s.statistic:+.2f}, r range {d[col].min():.2f}-{d[col].max():.2f} m")
    print(col, " | ".join(out))
