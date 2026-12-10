"""FS9: do post-stimulation transmissivities converge toward a common level? Implements the Docs-log entry
'2026-12-10 - PRE-REGISTRATION (not yet run): do post-stimulation transmissivities converge toward a common level?' (rev 480)
and the user's run order of 10 Dec 2026. Inputs are frozen by fs9_inputs.py (figures_out/fs9_inputs.json + fs9_inputs_rows.csv),
recorded in the log before this script was run. Choices the entry leaves open are fixed in CHOICES before any result is computed
(committed + tagged fs9-prereg-2026-12-10). No figure of gain against T0 is produced.
  python fs9_converge.py -> figures_out/fs9_summary[_k].json"""
import os, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
I = json.load(open('figures_out/fs9_inputs.json')); T = pd.read_csv('figures_out/fs9_inputs_rows.csv', index_col=0)
SIG = I['sigma']['value']; SIG_SENS = I['sigma']['single_test_sd']
assert abs(SIG - 0.15851) < 1e-4 and len(T) == 16
NB, NNULL = 10000, 20000
CHOICES = dict(
    data='log10 T (m2/s) pre/post = workbook campaign means (aperture_all_intervals.csv log k, converted back with the workbook rho g/mu and L); '
         '16 intervals, same packer interval pre and post (inj2p4 absent)',
    sigma='0.1585 = RMS repeat-based s.e. of a campaign mean (fs9_inputs); same sigma on both campaigns (error ratio 1); sensitivity (not part of '
          'the reading): single-test repeat SD 0.301',
    variance='sample variance (ddof = 1) throughout',
    main_case='pooled 16 intervals; injection (6) and monitoring (10) reported separately with the same statistics',
    bootstrap='10000 resamples of intervals with replacement, seed 1, percentile 95 % CI; R undefined if a resample has Var log T0 <= sigma^2 '
              '(count reported, excluded from the CI)',
    deming='orthogonal (Deming, lambda = 1) slope of log T1 on log T0; OLS alongside with the same bootstrap',
    null='as 8 Dec D/D0 null: x_t = mean + (x - mean) sqrt((Var x - sigma^2)/Var x); y_t = x_t + mean(dlogT) + u, u ~ N(0, s_u^2), '
         's_u^2 = max(Var(dlogT) - 2 sigma^2, 1e-4); observed = true + N(0, sigma) on each campaign independently; 20000 draws, '
         'rng 20261210; null computed separately for each group; "outside the 95 % range" = below the 2.5 % quantile of the null; '
         'one-sided p = fraction of null values <= observed',
    limits='step 5 excludes the intervals flagged at either limit in fs9_inputs (any campaign): inj1p1, inj2p1, inj2p3, prp2p1, prp2p2, prp3p2; '
           'no value is at the lower limit, so nothing is censored',
    fixed_effects='structure = S1 or S3 domain (8 + 8 intervals); FE slope = Deming slope on within-structure deviations of log T0 and log T1; '
                  'bootstrap resamples intervals within structure; R also reported within structure (pooled within-structure variances)',
    reading='convergence supported only if, in the main case: R < 1 with its 95 % CI upper bound < 1, Deming CI upper bound < 1, observed R and '
            'Deming slope both below the 2.5 % quantile of their null, and all of this again in step 5. Otherwise: "no convergence" if the R CI '
            'contains 1 and the slope CI contains 1; "divergence" if the R CI lower bound > 1; "inconclusive / partial" for any other combination',
    descriptive_k='k = T mu/(rho g L), L = packer interval length (workbook rho = 1000, g = 9.82, mu = 0.00089), i.e. the workbook log k; level = '
                  'mean log k1 of the injection intervals (and of all 16); Ingebritsen & Manning (2010) at z = 0.48 km')
x_all, y_all = T.logT0.values, T.logT1.values

def deming(x, y):
    sxx, syy, sxy = np.var(x, ddof=1), np.var(y, ddof=1), np.cov(x, y, ddof=1)[0, 1]
    if sxy == 0: return np.nan
    return (syy - sxx + np.sqrt((syy - sxx) ** 2 + 4 * sxy ** 2)) / (2 * sxy)
def ols(x, y): return np.cov(x, y, ddof=1)[0, 1] / np.var(x, ddof=1)
def Rratio(x, y, s):
    den = np.var(x, ddof=1) - s ** 2
    return (np.var(y, ddof=1) - s ** 2) / den if den > 0 else np.nan
def ci(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]

def analyse(idx, s=SIG, seed_null=20261210):
    x, y = x_all[idx], y_all[idx]; n = len(x); d = y - x
    out = dict(n=int(n), intervals=list(T.index[idx]), var_logT0=float(np.var(x, ddof=1)), var_logT1=float(np.var(y, ddof=1)),
               sd_logT0=float(np.std(x, ddof=1)), sd_logT1=float(np.std(y, ddof=1)), mean_dlogT=float(d.mean()),
               R=float(Rratio(x, y, s)), R_raw=float(np.var(y, ddof=1) / np.var(x, ddof=1)), deming=float(deming(x, y)), ols=float(ols(x, y)))
    rng = np.random.default_rng(1); Rb, Db, Ob = [], [], []
    for _ in range(NB):
        i = rng.integers(0, n, n); xb, yb = x[i], y[i]
        if np.var(xb) == 0: Rb.append(np.nan); Db.append(np.nan); Ob.append(np.nan); continue
        Rb.append(Rratio(xb, yb, s)); Db.append(deming(xb, yb)); Ob.append(ols(xb, yb))
    out.update(R_ci=ci(Rb), R_undefined=int(np.sum(~np.isfinite(Rb))), deming_ci=ci(Db), ols_ci=ci(Ob))
    # noise null
    vx = np.var(x, ddof=1) - s ** 2
    if vx <= 0: out['null'] = 'undefined (Var log T0 <= sigma^2)'; return out
    xt = x.mean() + (x - x.mean()) * np.sqrt(vx / np.var(x, ddof=1))
    su = np.sqrt(max(np.var(d, ddof=1) - 2 * s ** 2, 1e-4)); rng = np.random.default_rng(seed_null)
    Rn, Dn = np.empty(NNULL), np.empty(NNULL)
    for k in range(NNULL):
        X = xt + rng.normal(0, s, n); Y = xt + d.mean() + rng.normal(0, su, n) + rng.normal(0, s, n)
        Rn[k] = Rratio(X, Y, s); Dn[k] = deming(X, Y)
    out['null'] = dict(s_u=float(su), R_q025=float(np.nanpercentile(Rn, 2.5)), R_median=float(np.nanmedian(Rn)), R_q975=float(np.nanpercentile(Rn, 97.5)),
                       p_R=float(np.nanmean(Rn <= out['R'])), deming_q025=float(np.nanpercentile(Dn, 2.5)), deming_median=float(np.nanmedian(Dn)),
                       deming_q975=float(np.nanpercentile(Dn, 97.5)), p_deming=float(np.nanmean(Dn <= out['deming'])),
                       R_below_q025=bool(out['R'] < np.nanpercentile(Rn, 2.5)), deming_below_q025=bool(out['deming'] < np.nanpercentile(Dn, 2.5)))
    return out

def fixed_effects(idx, s=SIG):
    sub = T.iloc[idx]; x, y, g = sub.logT0.values, sub.logT1.values, sub.structure.values
    def dev(v, g): return v - pd.Series(v).groupby(g).transform('mean').values
    def fe(x, y, g):
        xd, yd = dev(x, g), dev(y, g); dof = len(x) - len(set(g))
        sxx, syy, sxy = (xd ** 2).sum() / dof, (yd ** 2).sum() / dof, (xd * yd).sum() / dof
        b = (syy - sxx + np.sqrt((syy - sxx) ** 2 + 4 * sxy ** 2)) / (2 * sxy) if sxy != 0 else np.nan
        Rw = (syy - s ** 2) / (sxx - s ** 2) if sxx > s ** 2 else np.nan
        return b, Rw, sxy / sxx if sxx > 0 else np.nan
    b, Rw, bo = fe(x, y, g); rng = np.random.default_rng(1); B, RR, BO = [], [], []
    groups = {k: np.where(g == k)[0] for k in sorted(set(g))}
    for _ in range(NB):
        i = np.concatenate([rng.choice(v, len(v)) for v in groups.values()])
        r = fe(x[i], y[i], g[i]); B.append(r[0]); RR.append(r[1]); BO.append(r[2])
    per = {}
    for k, v in groups.items():
        lvl = float(y[v].mean())
        per[k] = dict(n=int(len(v)), mean_logT1=lvl, sd_logT1=float(np.std(y[v], ddof=1)) if len(v) > 1 else None, mean_logT0=float(x[v].mean()),
                      start_below_level={iv: float(lvl - x0) for iv, x0 in zip(sub.index[v], x[v])})
    return dict(deming_FE=float(b), deming_FE_ci=ci(B), ols_FE=float(bo), ols_FE_ci=ci(BO), R_within=float(Rw), R_within_ci=ci(RR), per_structure=per)

def reading(main, ex):
    def ok(o): return (np.isfinite(o['R']) and o['R'] < 1 and o['R_ci'][1] < 1 and o['deming_ci'][1] < 1 and isinstance(o['null'], dict)
                       and o['null']['R_below_q025'] and o['null']['deming_below_q025'])
    if ok(main) and ok(ex): return 'CONVERGENCE SUPPORTED'
    if main['R_ci'][0] > 1: return 'DIVERGENCE'
    if main['R_ci'][0] <= 1 <= main['R_ci'][1] and main['deming_ci'][0] <= 1 <= main['deming_ci'][1]: return 'NO CONVERGENCE (R and slope consistent with 1)'
    return 'INCONCLUSIVE / PARTIAL'

ALL = np.arange(16); INJ = np.where(T.role == 'injection')[0]; MON = np.where(T.role == 'monitoring')[0]
OK = np.where(~T.at_limit.values)[0]
assert list(T.index[T.at_limit.values]) == ['inj1p1', 'inj2p1', 'inj2p3', 'prp2p1', 'prp2p2', 'prp3p2']
res = dict(choices=CHOICES, sigma=SIG)
for name, idx in (('pooled', ALL), ('injection', INJ), ('monitoring', MON)):
    res[f'step2_4_{name}'] = analyse(idx)
    res[f'step5_{name}'] = analyse(np.intersect1d(idx, OK))
    res[f'step6_FE_{name}'] = fixed_effects(idx)
    res[f'step6_FE_{name}_excl_limits'] = fixed_effects(np.intersect1d(idx, OK))
res['sensitivity_sigma_single_test'] = {n: analyse(i, s=SIG_SENS) for n, i in (('pooled', ALL), ('pooled_excl_limits', OK))}
res['reading_main'] = reading(res['step2_4_pooled'], res['step5_pooled'])
res['reading_injection'] = reading(res['step2_4_injection'], res['step5_injection'])
res['reading_monitoring'] = reading(res['step2_4_monitoring'], res['step5_monitoring'])
# step 8, descriptive
lk1 = T.logT1 + np.log10(0.00089 / (1000 * 9.82)) - np.log10(T.L_m)
res['step8'] = dict(L='packer interval length per interval (2-12.5 m; flowing thickness may be smaller, so k is a lower bound for the conducting zone)',
                    logk1_injection_mean=float(lk1[T.role == 'injection'].mean()), logk1_injection_range=[float(lk1[T.role == 'injection'].min()), float(lk1[T.role == 'injection'].max())],
                    logk1_all_mean=float(lk1.mean()), logk0_injection_mean=float((T.logT0 + np.log10(0.00089 / 9820) - np.log10(T.L_m))[T.role == 'injection'].mean()),
                    talwani_window=[-15.3, -13.3], ingebritsen_manning_logk_at_0p48km=float(-11.5 - 3.2 * np.log10(0.48)))
st = 'figures_out/fs9_summary'; k = 1
while os.path.exists(st + '.json'): st = f'figures_out/fs9_summary_{k}'; k += 1
json.dump(res, open(st + '.json', 'w'), indent=1, default=float); print('written', st)
print(json.dumps({k: v for k, v in res.items() if k != 'choices'}, indent=1, default=float))
