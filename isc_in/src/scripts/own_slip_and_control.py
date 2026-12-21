"""Point 2: predict each patch's permeability gain from its own measured slip (Krietsch et al. 2020) with one common dilation angle.
Point 5: aperture changes at the non-injected intervals as a control. Equivalent single-fracture cubic-law apertures."""
import numpy as np, pandas as pd
from scipy import optimize, stats
MU, RG = 1.2e-3, 9810.0
A = pd.read_csv("data/aperture_back_calc.csv", index_col=0)
SLIP = {"inj1p5": (0.2, 0.8), "inj1p2": (1.1, 1.4), "inj2p1": (0.70, 0.81), "inj1p1": (0.85, 1.1), "inj1p4": (0.6, 1.6)}
S = A.loc[list(SLIP)].copy(); S["s_lo"] = [v[0] for v in SLIP.values()]; S["s_hi"] = [v[1] for v in SLIP.values()]; S["s_mid"] = (S.s_lo + S.s_hi)/2
lk = lambda b_um, dk: np.log10(RG*(b_um*1e-6)**3/(12*MU)) + dk
def fit(slip, mode="own"):
    s = slip if mode == "own" else np.full(len(S), slip.mean())
    r = optimize.least_squares(lambda p: lk(S.b0_um.values + s*1e3*np.tan(np.radians(p[0])), S.dk.values) - S.logk1.values, [3.0], bounds=([0.01], [30]))
    J = r.jac; se = np.sqrt(np.linalg.inv(J.T@J)[0, 0]*(r.fun@r.fun)/(len(S) - 1))
    return r.x[0], se, np.sqrt(np.mean(r.fun**2)), lk(S.b0_um.values + s*1e3*np.tan(np.radians(r.x[0])), S.dk.values)
out = []
for lab, sl in (("mid", S.s_mid.values), ("low", S.s_lo.values), ("high", S.s_hi.values)):
    for mode in ("own", "uniform"):
        psi, se, rms, pred = fit(sl, mode); out.append(dict(slip=lab, mode=mode, psi_deg=psi, se=se, rms_logk1=rms))
        if lab == "mid": S[f"pred_{mode}"] = pred
R = pd.DataFrame(out); print(R.round(3).to_string(index=False))
# random slip draws within ranges: how often does 'own' beat 'uniform'?
rng = np.random.default_rng(0); wins = []; psis = []
for _ in range(2000):
    sl = rng.uniform(S.s_lo, S.s_hi); a = fit(sl, "own"); b = fit(sl, "uniform"); wins.append(a[2] < b[2]); psis.append(a[0])
print(f"random slips within ranges: own-slip fits better in {np.mean(wins)*100:.0f}% of draws; psi 5-95% {np.percentile(psis,5):.2f}-{np.percentile(psis,95):.2f} deg")
S["resid_own"] = S.logk1 - S.pred_own; S["resid_uniform"] = S.logk1 - S.pred_uniform
print(S[["zone", "s_lo", "s_hi", "b0_um", "db_um", "logk1", "pred_own", "pred_uniform", "resid_own", "resid_uniform"]].round(2).to_string())
S.round(3).to_csv("data/own_slip_prediction.csv")
# ---- point 5: non-injected intervals
K = pd.read_csv("data/pre_post_interval_k.csv", index_col=0).dropna(subset=["logk0", "logk1"]); P = pd.read_csv("data/refit_pulse_tests.csv"); dk = P[P.use == True].groupby("interval").dk.mean()
b = lambda l, d: (12*MU*10**(l - d)/RG)**(1/3)*1e6
K["dk"] = dk.loc[K.index].values; K["b0_um"] = b(K.logk0, K.dk); K["b1_um"] = b(K.logk1, K.dk); K["db_um"] = K.b1_um - K.b0_um
K["stimulated"] = K.index.isin(A.index); K.round(3).to_csv("data/aperture_all_intervals.csv")
print("\n", K[["stimulated", "logk0", "logk1", "dlogk", "b0_um", "b1_um", "db_um"]].round(1).sort_values("stimulated").to_string())
st, ns = K[K.stimulated], K[~K.stimulated]
print(f"\nstimulated (n={len(st)}): db median {st.db_um.median():.0f} um, range {st.db_um.min():.0f} to {st.db_um.max():.0f}; dlogk median {st.dlogk.median():.2f}")
print(f"non-injected (n={len(ns)}): db median {ns.db_um.median():.0f} um, range {ns.db_um.min():.0f} to {ns.db_um.max():.0f}; dlogk median {ns.dlogk.median():.2f}")
print("Mann-Whitney db: p = %.4f; dlogk: p = %.4f" % (stats.mannwhitneyu(st.db_um, ns.db_um).pvalue, stats.mannwhitneyu(st.dlogk, ns.dlogk).pvalue))
print("non-injected db vs zero (Wilcoxon): p = %.2f; signs +%d / -%d" % (stats.wilcoxon(ns.db_um).pvalue, (ns.db_um > 0).sum(), (ns.db_um < 0).sum()))
