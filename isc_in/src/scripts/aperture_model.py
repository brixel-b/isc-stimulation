"""Back-calculate equivalent hydraulic apertures from interval transmissivity (cubic law) before and after stimulation, and fit
aperture-based models to the six stimulated intervals. T = k * 10^(-dk) (dk from the pulse-test refits); single equivalent fracture:
b = (12 mu T / (rho g))^(1/3), mu = 1.2e-3 Pa s (~13 C), rho g = 9.81e3. Also per-fracture aperture with the logged number of fractures."""
import numpy as np, pandas as pd
from scipy import stats, optimize
MU, RG = 1.2e-3, 1000*9.81
K = pd.read_csv("data/pre_post_interval_k.csv", index_col=0); P = pd.read_csv("data/refit_pulse_tests.csv"); dk = P[P.use == True].groupby("interval").dk.mean()
H = pd.read_csv("data/hs_injection.csv").set_index("interval")
ST = ["inj1p5", "inj1p3", "inj1p2", "inj1p1", "inj2p1", "inj1p4"]
D = K.loc[ST, ["logk0", "logk1", "se0", "se1"]].copy(); D["zone"] = H.loc[ST, "shear_zone"].values; D["nfrac"] = H.loc[ST, "n_fractures"].values
D["L_m"] = (H.loc[ST, "bottom_m"] - H.loc[ST, "top_m"]).values; D["dk"] = dk.loc[ST].values
bT = lambda logk, dk_, n=1: (12*MU*10**(logk - dk_)/(RG*n))**(1/3)
D["b0_um"] = bT(D.logk0, D.dk)*1e6; D["b1_um"] = bT(D.logk1, D.dk)*1e6; D["db_um"] = D.b1_um - D.b0_um
D["b0_frac_um"] = bT(D.logk0, D.dk, D.nfrac)*1e6; D["b1_frac_um"] = bT(D.logk1, D.dk, D.nfrac)*1e6
lk = lambda b_um, dk_: np.log10(RG*(b_um*1e-6)**3/(12*MU)) + dk_                 # back to log k
y = D.logk1.values; b0 = D.b0_um.values; d_ = D.dk.values; n = len(y)
def fit(fun, p0):
    r = optimize.least_squares(lambda p: lk(fun(p, b0), d_) - y, p0); res = r.fun; k_ = len(p0)
    J = r.jac; cov = np.linalg.inv(J.T@J)*(res@res)/(n - k_); aicc = n*np.log(res@res/n) + 2*k_ + 2*k_*(k_+1)/(n-k_-1)
    return r.x, np.sqrt(np.diag(cov)), np.sqrt(np.mean(res**2)), aicc
m1 = fit(lambda p, b: b + p[0], [25.0])                       # constant added aperture
m2 = fit(lambda p, b: p[0] + p[1]*b, [19.0, 1.4])              # linear in b0
m3 = fit(lambda p, b: b*p[0], [2.0])                           # proportional (no added constant) -> constant k ratio
pl = stats.linregress(D.logk0, D.logk1 - D.logk0); res_pl = (D.logk0 + pl.intercept + pl.slope*D.logk0) - D.logk1
aicc_pl = n*np.log((res_pl**2).sum()/n) + 4 + 12/(n-3)
rng = np.random.default_rng(0); bs = []
for _ in range(3000):
    i = rng.integers(0, n, n); r = optimize.least_squares(lambda p: lk(b0[i] + p[0], d_[i]) - y[i], [25.0]); bs.append(r.x[0])
D.round(3).to_csv("data/aperture_back_calc.csv")
pd.set_option("display.width", 200); print(D[["zone", "L_m", "nfrac", "logk0", "logk1", "b0_um", "b1_um", "db_um", "b0_frac_um", "b1_frac_um"]].round(1).to_string())
print(f"\nM1 constant db: db = {m1[0][0]:.1f} ± {m1[1][0]:.1f} um (bootstrap 95% {np.percentile(bs,2.5):.1f}-{np.percentile(bs,97.5):.1f}); rms log k1 {m1[2]:.3f}; AICc {m1[3]:.1f}")
print(f"M2 linear: b1 = {m2[0][0]:.1f} (±{m2[1][0]:.1f}) + {m2[0][1]:.2f} (±{m2[1][1]:.2f}) b0; rms {m2[2]:.3f}; AICc {m2[3]:.1f}")
print(f"M3 proportional: b1 = {m3[0][0]:.2f} b0; rms {m3[2]:.3f}; AICc {m3[3]:.1f}")
print(f"power law in k: log k1/k0 = {pl.intercept:.2f} {pl.slope:+.3f} log k0; rms {np.sqrt(np.mean(res_pl**2)):.3f}; AICc {aicc_pl:.1f}")
pd.Series({"db_um": m1[0][0], "db_se": m1[1][0], "a_um": m2[0][0], "c": m2[0][1], "pl_int": pl.intercept, "pl_slope": pl.slope}).to_csv("data/aperture_model_params.csv")
