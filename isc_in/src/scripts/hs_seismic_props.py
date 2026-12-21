"""Per-stimulation seismic properties from the GTS-viewer catalogue (MA), compared with the permeability change at the injection interval."""
import numpy as np, pandas as pd
from scipy import stats
c = pd.read_csv("data/seismic_catalogue_viewer.csv"); H = pd.read_csv("data/hs_injection.csv").set_index("hs"); P = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
def mc_maxc(m, dm=0.1):
    e = np.arange(np.floor(m.min()/dm)*dm, m.max()+dm, dm); h, _ = np.histogram(m, e); return e[np.argmax(h)] + dm/2
def bval(m, mc, dm=0.1):
    x = m[m >= mc - dm/2]; n = len(x); b = np.log10(np.e)/(x.mean() - (mc - dm/2))
    sb = 2.3*b**2*np.sqrt(((x - x.mean())**2).sum()/(n*(n - 1)))          # Shi & Bolt (1982)
    return b, sb, n
rows = []
rng = np.random.default_rng(0)
for hs, g in c.groupby("hs"):
    g = g.dropna(subset=["MA"]); m = g.MA.values; X = g[["x", "y", "z"]].values; p0 = P.loc[hs, ["x", "y", "z"]].values.astype(float); d = np.linalg.norm(X - p0, axis=1)
    mc = mc_maxc(m) + 0.2; b, sb, n = bval(m, mc)
    bs = [bval(s, mc_maxc(s) + 0.2)[0] for s in (rng.choice(m, len(m)) for _ in range(500))]
    V = H.loc[hs, "V_injected_L"]/1000.0
    M0 = 10**(1.5*m)                                                     # relative moment (MA treated as a moment magnitude)
    sig = np.log10(n) - np.log10(V) + b*mc                               # seismogenic index, Shapiro et al. (2010)
    ev = np.linalg.eigvalsh(np.cov((X - X.mean(0)).T)) if len(X) > 3 else [np.nan]*3
    rows.append(dict(hs=hs, zone=H.loc[hs, "shear_zone"], interval=H.loc[hs, "interval"], logT0=np.log10(H.loc[hs, "T_pre"]), dlogT=np.log10(H.loc[hs, "T_post"]/H.loc[hs, "T_pre"]),
                     V_m3=V, N=len(m), Mc=round(mc, 2), N_ge_Mc=n, b=b, b_se=sb, b_boot_sd=np.std(bs), MA_max=m.max(), MA_mean=m.mean(), MA_med=np.median(m),
                     log_sumM0_rel=np.log10(M0.sum()), log_sumM0_per_V=np.log10(M0.sum()/V), Sigma=sig, N_per_m3=len(m)/V,
                     r50_m=np.median(d), r90_m=np.percentile(d, 90), cloud_planarity=1 - np.sqrt(ev[0]/ev[1]) if len(X) > 3 else np.nan,
                     duration_h=(pd.to_datetime(g.time_utc).max() - pd.to_datetime(g.time_utc).min()).total_seconds()/3600))
D = pd.DataFrame(rows).set_index("hs").loc[["HS8", "HS3", "HS2", "HS1", "HS4", "HS5"]]
D.round(3).to_csv("data/hs_seismic_vs_permeability.csv")
pd.set_option("display.width", 250); print(D.round(2).T)
print("\nSpearman / Pearson with dlogT (n=6)  and within S1 only (n=4, Pearson)")
for k in ["logT0", "V_m3", "N", "b", "MA_max", "MA_mean", "log_sumM0_rel", "log_sumM0_per_V", "Sigma", "r50_m", "r90_m", "cloud_planarity"]:
    rs, ps = stats.spearmanr(D[k], D.dlogT); rp, pp = stats.pearsonr(D[k], D.dlogT); s1 = D[D.zone.str.startswith("S1")]; r1, p1 = stats.pearsonr(s1[k], s1.dlogT)
    print(f"{k:18s} rho={rs:+.2f} (p={ps:.2f})  r={rp:+.2f} (p={pp:.2f})   S1: r={r1:+.2f} R2={r1**2:.2f} (p={p1:.2f})")
