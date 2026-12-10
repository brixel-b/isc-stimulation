"""FS9 step 1 (inputs only, no test statistic): noise sigma, pulse-test resolution limits, interval pairs, post-test timing.
Implements step 1 of the Docs-log entry '2026-12-10 - PRE-REGISTRATION (not yet run): do post-stimulation transmissivities
converge toward a common level?' (rev 480). Computes nothing about Var log T1 / Var log T0 or the slope.

Sources (copied unchanged into data/fs9/ from the session inputs):
  aperture_all_intervals.csv  Bernard's workbook pulse-test log k per interval, mean of n tests, se = s.e. of the mean
                              (= data/pre_post_interval_k.csv of the k1/k0 analysis; identical to 5e-4)
  preHs_jan2017_pt.xlsx       interval lengths L (row 'L') and workbook constants rho = 1000, g = 9.82, mu = 0.00089
  refit_pulse_tests.csv       per-test CBP refit (Bredehoeft & Papadopulos 1980 pulse form, S = 1e-6): Cs, logT_wb, h_first
  pre_pt/, post_pt/           normalised pulse curves t, H/H0 (for H/H0 at end of record)
  inventory_*_PT.csv          test dates and field notes;  hs_injection.csv  stimulation dates
  pre_repeatability.csv       structure domain (s1/s3) per interval
  python fs9_inputs.py -> figures_out/fs9_inputs[_k].json + fs9_inputs_rows[_k].csv"""
import os, re, glob, json, numpy as np, pandas as pd
from scipy.special import j0, j1, y0, y1
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
D = '../../data'; F9 = f'{D}/fs9'
A = pd.read_csv(f'{D}/aperture_all_intervals.csv', index_col=0); IV = list(A.index)
X = pd.read_excel(f'{F9}/preHs_jan2017_pt.xlsx', sheet_name='test intervals properties', header=None)
r = X.index[X.iloc[:, 0] == 'testInterval'][0]
L = {str(k): float(v) for k, v in zip(X.iloc[r, 2:], X.iloc[r + 1, 2:])}
RHO, G, MU = 1000.0, 9.82, 0.00089
# reproduce the workbook k -> T conversion exactly
logT0 = A.logk0 + np.log10(RHO * G / MU) + np.log10([L[k] for k in IV]); logT1 = A.logk1 + np.log10(RHO * G / MU) + np.log10([L[k] for k in IV])
R = pd.read_csv(f'{F9}/refit_pulse_tests.csv'); R = R[R.use.astype(bool)]
chk = R.dropna(subset=['logT_wb']).groupby(['interval', 'campaign']).logT_wb.mean()

# --- sigma: repeat-test noise of the per-interval values (means of n repeat tests) ---------------------------
se = pd.concat([A.se0.where(A.n0 > 1), A.se1.where(A.n1 > 1)]).dropna()
sig_value = float(np.sqrt(np.mean(se ** 2)))            # RMS s.e. of a campaign mean, repeat-based (n >= 2 only)
# single-test repeat SD, pooled over interval-campaigns with >= 2 workbook tests (sensitivity, upper bound)
g = R.dropna(subset=['logT_wb']).groupby(['interval', 'campaign']).logT_wb
ss = sum(((v - v.mean()) ** 2).sum() for _, v in g if len(v) > 1); dof = sum(len(v) - 1 for _, v in g if len(v) > 1)
sig_single = float(np.sqrt(ss / dof))

# --- resolution limits ---------------------------------------------------------------------------------------
def read_curve(p):
    raw = open(p).read().splitlines(); skip = 1 if not (raw[0][0].isdigit() or raw[0][0] == '-') else 0
    d = np.genfromtxt(p, delimiter=',' if '/pre_pt/' in p else None, skip_header=skip); d = d[~np.isnan(d).any(1)]
    return d[:, 0], d[:, -1] if d.shape[1] == 2 else d[:, 2] if d.shape[1] == 3 else d[:, 3]
def curve_file(tid, camp):
    if camp == 'post': return f'{F9}/post_pt/{tid}.txt'
    c = [f'{F9}/pre_pt/{tid}{s}.txt' for s in ('_clean', '', '_spline')]; return next(p for p in c if os.path.exists(p))
hend, dt, tend = [], [], []
for _, row in R.iterrows():
    t, h = read_curve(curve_file(row.test, row.campaign)); tp = t[t > 0.05]
    hend.append(float(h[-1])); dt.append(float(np.median(np.diff(tp))) if len(tp) > 1 else np.nan); tend.append(float(t[-1]))
R = R.assign(h_end=hend, dt=dt, t_end=tend)
R['at_upper'] = R.h_first < 0.5                         # pulse half-decayed before the first sample: T not resolved from above
R['at_lower'] = R.h_end > 0.97                          # < 3 % decay by end of record: no fit window (refit uses 0.97 >= H/H0 >= 0.03)
U = np.logspace(-7, 3.5, 3000); LNU = np.log(U)
def Fcbp(alpha, beta):
    f = (U * j0(U) - 2 * alpha * j1(U)) ** 2 + (U * y0(U) - 2 * alpha * y1(U)) ** 2
    return 8 * alpha / np.pi ** 2 * np.trapezoid(np.exp(-beta * U ** 2 / alpha) / (U * f) * U, LNU)
RS = {'inj': 0.073, 'prp': 0.065}
def Tlim(Cs, rs, t, target):
    a = np.pi * rs ** 2 * 1e-6 / Cs
    return brentq(lambda lt: Fcbp(a, np.pi * 10 ** lt * t / Cs) - target, -16, 0)
R['logT_upper'] = [Tlim(c, RS[i[:3]], d, 0.5) for c, i, d in zip(R.Cs, R.interval, R.dt)]
R['logT_lower'] = [Tlim(c, RS[i[:3]], te, 0.97) for c, i, te in zip(R.Cs, R.interval, R.t_end)]
lim = R.groupby(['interval', 'campaign']).agg(n=('test', 'size'), n_upper=('at_upper', 'sum'), n_lower=('at_lower', 'sum'),
                                              logT_upper=('logT_upper', 'median'), logT_lower=('logT_lower', 'median'))
lim['flag_upper'] = lim.n_upper >= lim.n / 2; lim['flag_lower'] = lim.n_lower >= lim.n / 2
# field notes of non-analysable tests ('too permeable', 'no dP', 'barely any dP') in the same interval and campaign
note = {}
for c in ('pre', 'post'):
    inv = pd.read_csv(f'{F9}/inventory_{c}_PT.csv')
    for _, q in inv.iterrows():
        k = str(q.interval).replace('.', '').lower()
        if isinstance(q.notes, str) and re.search(r'too permeable|no dp|barely any dp', q.notes, re.I) and q.analysable != 'A':
            note.setdefault((k, c), []).append(f'{q.test_id}: {q.notes}')
for (k, c), v in note.items():
    if (k, c) in lim.index: lim.loc[(k, c), 'flag_upper'] = True
# --- timing ---------------------------------------------------------------------------------------------------
H = pd.read_csv(f'{F9}/hs_injection.csv'); own = dict(zip(H.interval, pd.to_datetime(H.date))); last = pd.to_datetime(H.date).max()
P = pd.read_csv(f'{F9}/inventory_post_PT.csv'); P['k'] = P.interval.str.replace('.', '', regex=False).str.lower()
P['d'] = pd.to_datetime(P.date)
# --- structure ------------------------------------------------------------------------------------------------
Q = pd.read_csv(f'{F9}/pre_repeatability.csv'); dom = {}
for _, q in Q.iterrows():
    for tok in str(q.lab).split(','):
        if re.fullmatch(r'(inj|prp)\dp\d', tok.strip()): dom[tok.strip()] = q.dom.upper()
zone = dict(zip(H.interval, H.shear_zone))
rows = []
for k in IV:
    pa = P[(P.k == k) & (P.analysable == 'A')]; p = (pa if len(pa) else P[P.k == k]).d; ref = own.get(k, last)
    up = [bool(lim.loc[(k, c), 'flag_upper']) if (k, c) in lim.index else False for c in ('pre', 'post')]
    lo = [bool(lim.loc[(k, c), 'flag_lower']) if (k, c) in lim.index else False for c in ('pre', 'post')]
    rows.append(dict(interval=k, role='injection' if A.stimulated[k] else 'monitoring', structure=dom[k], zone=zone.get(k, ''),
                     stimulation='hydraulic shearing (HS, Feb 2017)' if A.stimulated[k] else 'none (monitoring)', L_m=L[k],
                     logT0=float(logT0[k]), logT1=float(logT1[k]), n0=int(A.n0[k]), n1=int(A.n1[k]), se0=float(A.se0[k]), se1=float(A.se1[k]),
                     wb_check_pre=float(chk.get((k, 'pre'), np.nan)), wb_check_post=float(chk.get((k, 'post'), np.nan)),
                     upper_pre=up[0], upper_post=up[1], lower_pre=lo[0], lower_post=lo[1], at_limit=any(up + lo),
                     ref_shutin=str(ref.date()), ref_kind='own stimulation' if k in own else 'last stimulation (HS1)',
                     post_dates=';'.join(sorted({str(x.date()) for x in p})), days_min=int((p.min() - ref).days), days_max=int((p.max() - ref).days),
                     notes=' | '.join(note.get((k, 'pre'), []) + note.get((k, 'post'), []))))
T = pd.DataFrame(rows).set_index('interval')
out = dict(sigma=dict(value=sig_value, definition='RMS of the per-interval standard errors of the campaign means, repeat-based values only '
                      '(n >= 2 tests; n = 1 values carry a curve-fit error only and are excluded from the estimate)', n_values=int(len(se)),
                      single_test_sd=sig_single, single_test_dof=int(dof), source='aperture_all_intervals.csv se0/se1 (Bernard workbook, Jan/Mar 2017 repeats); '
                      'single-test SD from per-test workbook log T in refit_pulse_tests.csv'),
           limits=dict(rule_upper='at upper limit if >= half of the used tests of that interval-campaign have H/H0 < 0.5 at the first sample '
                       '(refit flag "decay faster than sampling"), or a non-analysable test of that interval-campaign is noted as too permeable / no dP / barely any dP',
                       rule_lower='at lower limit if >= half of the used tests have H/H0 > 0.97 at the end of the record (< 3 % decay, no fit window)',
                       nominal_logT_upper=dict(median=float(R.logT_upper.median()), p10=float(R.logT_upper.quantile(.1)), p90=float(R.logT_upper.quantile(.9))),
                       nominal_logT_lower=dict(median=float(R.logT_lower.median()), p10=float(R.logT_lower.quantile(.1)), p90=float(R.logT_lower.quantile(.9))),
                       nominal_def='CBP pulse solution, S = 1e-6, per-test Cs and rs: upper = T that halves H/H0 within one sampling step; lower = T that '
                       'decays H/H0 by only 3 % at the end of the record (refit convention of T; the workbook T differs from the refit by a test-dependent offset)',
                       sampling_s=dict(median=float(R.dt.median()), max=float(R.dt.max())), record_s=dict(median=float(R.t_end.median()), min=float(R.t_end.min()))),
           n_intervals=len(T), at_limit=list(T.index[T.at_limit]), not_at_limit=list(T.index[~T.at_limit]))
os.makedirs('figures_out', exist_ok=True); st = 'figures_out/fs9_inputs'; k = 1
while os.path.exists(st + '.json'): st = f'figures_out/fs9_inputs_{k}'; k += 1
json.dump(out, open(st + '.json', 'w'), indent=1); T.to_csv(st.replace('fs9_inputs', 'fs9_inputs_rows') + '.csv')
lim.to_csv(st.replace('fs9_inputs', 'fs9_inputs_limits') + '.csv')
print(json.dumps(out, indent=1)); print(T.drop(columns=['notes']).to_string()); print(T.notes[T.notes != ''].to_string()); print(lim.to_string())
