"""Additive (constant added aperture) cubic-law model: fits and applications (26 Dec 2026, DESCRIPTIVE, not pre-registered).
A. Grimsel ISC, 6 stimulated intervals: absolute log k0 and dk from isc_in/src/data (pre_post_interval_k.csv, refit_pulse_tests.csv),
   gains original (dlogk_original) and adopted refit (out/pr/intervals.csv dlogT_refit). Per-interval db with errors, constant-db fit
   (chi2), power-increment model db = A*(b0/b_ref)^p (p = 0 additive, 1 multiplicative), slope of G vs log T0.
B. BedrettoLab ST1 (Broker et al. 2024, Geothermics 124, 103126, Tables 1-2 as read from the article page 26 Dec 2026): T pre/post, 8 intervals.
C. Achtziger-Zupancic et al. (2017) crystalline k-z database (isc_in/src/data/achtziger2017_kz.csv): forward prediction only (no pairs):
   gain distribution for db = 26 and 46 um, k -> b with an assumed fracture spacing s (k = b^3/(12 s)), s = 0.1, 1, 10 m.
usage: python3 -I additive_model_v1.py -> out/additive_model_v1.json"""
import os, json, numpy as np, pandas as pd
from scipy import stats, optimize
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTF = os.path.join(EX, "out", "additive_model_v1.json"); assert not os.path.exists(OUTF)
RG = 9810.0; LN = np.log(10)
bT = lambda T, mu: (12*mu*T/RG)**(1/3)            # equivalent hydraulic aperture (m), single fracture
out = {"note": "descriptive; not pre-registered", "mu_Pa_s": {"grimsel": 1.2e-3, "bedretto": 1.0e-3}}

def analyse(logT0, G, sG, s0, mu, label):
    T0 = 10**logT0; b0 = bT(T0, mu)*1e6; b1 = bT(T0*10**G, mu)*1e6; db = b1 - b0
    s1 = np.sqrt(s0**2 + sG**2)                      # error on log T1 (independent pre/post errors assumed)
    sdb = (LN/3)*np.sqrt((b1*s1)**2 + (b0*s0)**2)
    w = 1/sdb**2; dbw = (w*db).sum()/w.sum(); chi2 = float((w*(db - dbw)**2).sum()); dof = len(db) - 1
    r = stats.linregress(logT0, G); rho = stats.spearmanr(logT0, G)
    # constant-db least squares in G space (unweighted, as in Nov) and power-increment model
    fc = optimize.least_squares(lambda p: 3*np.log10(1 + np.maximum(p[0], 1e-9)/b0) - G, [30.0])
    bref = float(np.exp(np.mean(np.log(b0))))
    def gp(p): d = p[0]*(b0/bref)**p[1]; return 3*np.log10(np.maximum(1 + d/b0, 1e-12))
    fp = optimize.least_squares(lambda p: gp(p) - G, [30.0, 0.0])
    J = fp.jac; res = fp.fun; cov = np.linalg.pinv(J.T@J)*(res@res)/max(len(G) - 2, 1)
    return {"label": label, "n": int(len(G)), "b0_um": np.round(b0, 1).tolist(), "b1_um": np.round(b1, 1).tolist(), "db_um": np.round(db, 1).tolist(),
            "sdb_um": np.round(sdb, 1).tolist(), "db_weighted_mean_um": round(float(dbw), 1), "chi2_const_db": round(chi2, 1), "dof": dof,
            "p_const_db": float(stats.chi2.sf(chi2, dof)), "slope_G_vs_logT0": round(float(r.slope), 3), "slope_se": round(float(r.stderr), 3),
            "slope_p": float(r.pvalue), "R2": round(float(r.rvalue**2), 3), "spearman_rho": round(float(rho.correlation), 3), "spearman_p": float(rho.pvalue),
            "const_db_fit_um": round(float(fc.x[0]), 1), "const_db_rms_log": round(float(np.sqrt((fc.fun**2).mean())), 3),
            "mult_rms_log": round(float(G.std(ddof=0)), 3), "power_increment": {"A_um_at_bref": round(float(fp.x[0]), 1), "bref_um": round(bref, 1),
            "p": round(float(fp.x[1]), 2), "p_se": round(float(np.sqrt(cov[1, 1])), 2), "rms_log": round(float(np.sqrt((res**2).mean())), 3)}}

# A. Grimsel
R = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0)
K = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "pre_post_interval_k.csv"), index_col=0)
P = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "refit_pulse_tests.csv")); dk = P[P.use == True].groupby("interval").dk.mean()
S = list(R.index[R.stimulated == True]); logT0 = (K.loc[S, "logk0"] - dk.reindex(S)).values
Go = R.loc[S, "dlogk_original"].values; sGo = K.loc[S, "se_d"].values
Gr = R.loc[S, "dlogT_refit"].values; sGr = np.sqrt((R.loc[S, "pre_logtau_rng"]/2)**2 + (R.loc[S, "post_logtau_rng"]/2)**2).values
s0 = K.loc[S, "se0"].values
out["grimsel"] = {"intervals": S, "logT0": np.round(logT0, 3).tolist(), "G_original": Go.round(3).tolist(), "G_refit": Gr.round(3).tolist(),
                  "sG_refit_halfrange": sGr.round(3).tolist(),
                  "original": analyse(logT0, Go, sGo, s0, 1.2e-3, "Grimsel original gains"),
                  "refit": analyse(logT0, Gr, sGr, s0, 1.2e-3, "Grimsel adopted refit gains")}
# B. Bedretto (T in m2/s; interval: (pre, post, length m))
BD = {7: (3.0e-7, 2.3e-7, 35.1), 8: (3.3e-8, 2.3e-7, 30.1), 9: (4.1e-8, 2.3e-8, 14.4), 10: (1.8e-8, 1.5e-8, 17.3), 11: (5.6e-8, 4.0e-8, 18.3),
      12: (1.9e-8, 1.2e-8, 7.5), 13: (8.4e-7, 8.4e-7, 18.2), 14: (2.3e-9, 5.6e-8, 54.8)}
iv = sorted(BD); T0b = np.array([BD[i][0] for i in iv]); T1b = np.array([BD[i][1] for i in iv]); Gb = np.log10(T1b/T0b)
sB = np.full(len(iv), 0.2)                               # assumed 0.2 log error per value (not given in the paper)
out["bedretto"] = {"intervals": iv, "logT0": np.round(np.log10(T0b), 3).tolist(), "G": np.round(Gb, 3).tolist(), "sigma_assumed_log": 0.2,
                   "all8": analyse(np.log10(T0b), Gb, np.sqrt(2)*sB, sB, 1.0e-3, "Bedretto all 8"),
                   "reactivated": "intervals 8 and 14 increased; 13 highest T0, unchanged; others small decreases within stated fitting uncertainty"}
# C. AZ k-z forward prediction
AZ = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "achtziger2017_kz.csv"))
pred = {}
for zlab, (z1, z2) in {"0.3-1 km": (300, 1000), "1-3 km": (1000, 3000), ">3 km": (3000, 1e9)}.items():
    k = 10**AZ.logk[(AZ.z_m >= z1) & (AZ.z_m < z2)].values; row = {"n": int(len(k)), "median_logk": round(float(np.log10(np.median(k))), 2),
          "iqr_logk": [round(float(x), 2) for x in np.percentile(np.log10(k), [25, 75])]}
    for s in (0.1, 1.0, 10.0):
        b0 = (12*k*s)**(1/3)*1e6
        for db in (26.0, 46.0):
            G = 3*np.log10(1 + db/b0); lk1 = np.log10(k) + G
            row[f"s{s:g}_db{db:g}"] = {"b0_median_um": round(float(np.median(b0)), 1), "G_median": round(float(np.median(G)), 2),
                 "G_p10_p90": [round(float(x), 2) for x in np.percentile(G, [10, 90])], "frac_G_gt1": round(float((G > 1).mean()), 3),
                 "spread_logk_before_after": [round(float(np.std(np.log10(k))), 2), round(float(np.std(lk1)), 2)]}
    pred[zlab] = row
out["achtziger_forward"] = {"assumption": "k = b^3/(12 s): one equivalent fracture per spacing s; database has no pre/post pairs", "by_depth": pred}
json.dump(out, open(OUTF, "x"), indent=1)
for k_ in ("original", "refit"):
    a = out["grimsel"][k_]; print(k_, {x: a[x] for x in ("db_um", "sdb_um", "db_weighted_mean_um", "chi2_const_db", "p_const_db", "slope_G_vs_logT0", "slope_se", "R2", "const_db_fit_um", "const_db_rms_log", "mult_rms_log", "power_increment")})
a = out["bedretto"]["all8"]; print("bedretto", out["bedretto"]["G"], {x: a[x] for x in ("b0_um", "db_um", "slope_G_vs_logT0", "slope_se", "slope_p", "R2", "spearman_rho", "spearman_p", "power_increment")})
for z, r in pred.items(): print(z, r["n"], r["median_logk"], {k_: (v["b0_median_um"], v["G_median"], v["frac_G_gt1"], v["spread_logk_before_after"]) for k_, v in r.items() if k_.startswith("s")})
