"""FS8: interval transmissivity gain vs local cumulative seismic moment. Implements the Docs-log entry
'2026-12-10 - PRE-REGISTRATION (not yet run): interval transmissivity gain vs local cumulative seismic moment' (written by the
user, rev 476) as written. Implementation choices the entry leaves open are fixed here BEFORE any result is computed
(committed + tagged fs8-prereg-2026-12-10) and listed in CHOICES below.

Data: T pre/post = Bernard's pulse-test k (data/aperture_all_intervals.csv, 16 intervals; inj2p4 absent) x interval length;
catalogue = Villiger et al. v09 (catalog/cat.csv, 5139 events); interval geometry = data/ISC_interval_coordinates.csv
(top/bottom 3D points, same local frame as the catalogue).
  python fs8_moment.py -> figures_out/fs8_summary[_k].json + _rows.csv"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
DA, CAT = '../../data', '/home/claude/catalog/cat.csv'
RHOG, MU = 9810.0, 1e-3
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']                       # sitesec.ORDER (rotation seeds use its index)
INJ = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1')
ROT_SEEDS = list(range(3, 51))                                            # the 48 seeds of the site_v7_main events_rot null
CHOICES = dict(
    events='HS1-HS8 events only (8-15 Feb 2017), all between the Jan 2017 pre and Mar 2017 post pulse tests; HF2-HF8 (May 2017) excluded; '
           'MA = -7 placeholder rows (no magnitude) excluded',
    magnitude='catalogue MA (amplitude-based local magnitude); Mw: measured Mw where given (95 events), else MA + c, c = mean(Mw - MA) over '
              'all catalogue events with Mw (slope-1 calibration of catalog/moments.py); sensitivities: OLS and RMA calibrations',
    M0='M0 = 10^(1.5 Mw + 9.1) N m; sum over events within R (3D) of the interval segment top-bottom',
    Mc='maximum curvature of the MA histogram (0.1 bins), HS events',
    R='main 3 m (location uncertainty check below: median 3D half-width of the catalogue location quantiles 0.68 m, p90 1.28 m, '
      'i.e. < 3 m, so R = 3 m stays the main case); sensitivities 1.5 and 5 m',
    T='T = k rho g L / mu, L = bottom_m - top_m of the packer interval (rho g = 9810 Pa/m, mu = 1e-3 Pa s); Delta log T = dlogk',
    noise='2 sigma repeat noise = 2 se_d (per-interval s.e. of dlogk from repeat pulse tests, aperture_all_intervals.csv)',
    tests_1_2='both responses (Delta T and Delta log T) reported side by side; subset Delta T > 0 and sum M0 > 0; OLS of log10 response on '
              'log10 sum M0, bootstrap over intervals 10000 (seed 1), percentile 95% CI',
    null='rotated clouds: each HS cloud rotated about its injection-interval midpoint, in the plane of the 2D site model (site_geom Vt[0], Vt[1]), '
         'by theta = default_rng([seed, 99, ORDER.index(hs)]).uniform(0, 2 pi) for the 48 seeds 3-50 (= sitesec events_rot); '
         'label swap: sum M0 permuted across the 16 intervals, 10000 (seed 2); statistic recomputed incl. the subset rule; '
         'reported: rho_real - mean(rho_null), and the fraction of null rho >= rho_real',
    aseismic='count: Delta log T > 2 se_d and no event with MA >= Mc within R. Reverse ("large sum M0, no gain"; the entry does not '
             'define "large"): sum M0 >= median of the non-zero sum M0 values and Delta log T <= 2 se_d',
    lam='k = T mu / (rho g L) -> Delta k = k1 - k0 (= pulse-test k); lambda = Delta k / (sum M0)^(2/3); band 1e-3 to 1e-1 x lambda_max with '
        'lambda_max = 1.1e-27 as stated by Yu et al. (2026) (its units/derivation could not be reproduced: descriptive only)',
    groups='injection = the 6 stimulated intervals; monitoring = the other 10; pooled',
    reading='supports moment scaling if rho > 0 with p < 0.05 (Spearman p), real > null (both nulls), and slope CI contains 2/3 or 1 '
            '(main case: R = 3 m, Delta T, pooled, slope-1 calibration)')
A = pd.read_csv(f'{DA}/aperture_all_intervals.csv', index_col=0)
IC = pd.read_csv(f'{DA}/ISC_interval_coordinates.csv'); IC = IC[IC.kind == 'monitoring'].copy()
IC['key'] = IC.interval.str.replace('.', '', regex=False).str.lower(); IC = IC.set_index('key')
G = json.load(open('../field/site_geom.json')); Vt = np.array(G['Vt'], float)
d = pd.read_csv(CAT); d = d[d.MA > -6.9]
cal = d.dropna(subset=['Mw'])
p_ols = np.polyfit(cal.MA, cal.Mw, 1)
p_rma = [cal.Mw.std() / cal.MA.std()]; p_rma.append(cal.Mw.mean() - p_rma[0] * cal.MA.mean())
c1 = float((cal.Mw - cal.MA).mean())
CALS = {'slope1': lambda m: m + c1, 'OLS': lambda m: np.polyval(p_ols, m), 'RMA': lambda m: np.polyval(p_rma, m)}
E = d[d.exp.str.startswith('HS')].copy(); P0 = E[['sx', 'sy', 'sz']].values.astype(float); HSv = E.exp.values
b = np.round(E.MA / 0.1) * 0.1; MC = float(b.value_counts().idxmax())
MW = {k: np.where(E.Mw.notna(), E.Mw, f(E.MA.values)) for k, f in CALS.items()}
M0 = {k: 10 ** (1.5 * v + 9.1) for k, v in MW.items()}
IV = list(A.index)
seg = {k: (IC.loc[k, ['x_top', 'y_top', 'z_top']].values.astype(float), IC.loc[k, ['x_bot', 'y_bot', 'z_bot']].values.astype(float)) for k in IV}
Lint = {k: float(IC.loc[k, 'bottom_m'] - IC.loc[k, 'top_m']) for k in IV}
mid = lambda k: IC.loc[k, ['x_mid', 'y_mid', 'z_mid']].values.astype(float)
T0 = {k: 10 ** A.logk0[k] * RHOG * Lint[k] / MU for k in IV}; T1 = {k: 10 ** A.logk1[k] * RHOG * Lint[k] / MU for k in IV}


def segdist(P, a, bb):
    v = bb - a; t = np.clip((P - a) @ v / (v @ v), 0, 1); return np.linalg.norm(P - (a + np.outer(t, v)), axis=1)


def sums(P, R, cal='slope1', mc_only=False):
    m0 = M0[cal] * ((E.MA.values >= MC - 1e-9) if mc_only else 1.0); out = {}
    for k in IV:
        dd = segdist(P, *seg[k]); w = dd <= R; out[k] = (float(m0[w].sum()), int(w.sum()), int((w & (E.MA.values >= MC - 1e-9)).sum()))
    return out


def rotated(seed):
    P = P0.copy()
    for h in ORDER:
        m = HSv == h
        th = np.random.default_rng([seed, 99, ORDER.index(h)]).uniform(0, 2 * np.pi); c = mid(INJ[h])
        X = P[m] - c; u, v = X @ Vt[1], -(X @ Vt[0]); w = X - np.outer(u, Vt[1]) + np.outer(v, Vt[0])   # w: out-of-plane remainder
        ur, vr = np.cos(th) * u - np.sin(th) * v, np.sin(th) * u + np.cos(th) * v
        P[m] = c + np.outer(ur, Vt[1]) - np.outer(vr, Vt[0]) + w
    return P


def table(S):
    R_ = pd.DataFrame({k: dict(sumM0=S[k][0], n=S[k][1], n_mc=S[k][2], T0=T0[k], T1=T1[k], dT=T1[k] - T0[k], dlogT=A.dlogk[k], se=A.se_d[k],
                               inj=bool(A.stimulated[k]), L=Lint[k], k0=10 ** A.logk0[k], k1=10 ** A.logk1[k]) for k in IV}).T
    for c in R_.columns:
        if c != 'inj': R_[c] = R_[c].astype(float)
    return R_


def rho(R_, resp):
    q = R_[(R_.dT > 0) & (R_.sumM0 > 0)]
    if len(q) < 3: return np.nan, np.nan, len(q)
    y = np.log10(q.dT) if resp == 'dT' else q.dlogT
    r, p = spearmanr(np.log10(q.sumM0), y); return float(r), float(p), int(len(q))


def slope(R_, resp, B=10000, seed=1):
    q = R_[(R_.dT > 0) & (R_.sumM0 > 0)]
    if len(q) < 3: return dict(n=len(q))
    x = np.log10(q.sumM0.values); y = np.log10(q.dT.values) if resp == 'dT' else q.dlogT.values
    s0 = float(np.polyfit(x, y, 1)[0]); rng = np.random.default_rng(seed); bs = []
    for _ in range(B):
        i = rng.integers(0, len(q), len(q))
        if np.ptp(x[i]) > 0: bs.append(np.polyfit(x[i], y[i], 1)[0])
    ci = np.percentile(bs, [2.5, 97.5]).tolist()
    return dict(n=len(q), slope=s0, ci=ci, contains_2_3=bool(ci[0] <= 2 / 3 <= ci[1]), contains_1=bool(ci[0] <= 1 <= ci[1]))


def run(R=3.0, cal='slope1', mc_only=False, group=None, nulls=False):
    S = sums(P0, R, cal, mc_only); T_ = table(S)
    if group is not None: T_ = T_[T_.inj == group]
    out = {resp: dict(zip(('rho', 'p', 'n'), rho(T_, resp)), **{'ols': slope(T_, resp)}) for resp in ('dT', 'dlogT')}
    if nulls:
        for resp in ('dT', 'dlogT'):
            r0 = out[resp]['rho']; rr = []
            for sd in ROT_SEEDS:
                Tr = table(sums(rotated(sd), R, cal, mc_only))
                if group is not None: Tr = Tr[Tr.inj == group]
                rr.append(rho(Tr, resp)[0])
            rr = np.array(rr, float); rng = np.random.default_rng(2); ls = []
            for _ in range(10000):
                Tp = T_.copy(); Tp['sumM0'] = rng.permutation(T_.sumM0.values); ls.append(rho(Tp, resp)[0])
            ls = np.array(ls, float)
            out[resp]['null_rot'] = dict(n=int(np.isfinite(rr).sum()), mean=float(np.nanmean(rr)), diff=float(r0 - np.nanmean(rr)), frac_ge=float(np.nanmean(rr >= r0)))
            out[resp]['null_swap'] = dict(n=int(np.isfinite(ls).sum()), mean=float(np.nanmean(ls)), diff=float(r0 - np.nanmean(ls)), frac_ge=float(np.nanmean(ls[np.isfinite(ls)] >= r0)))
    return out, T_


def main():
    res = dict(choices=CHOICES, n_events_HS=int(len(E)), Mc=MC, n_ge_Mc=int((E.MA >= MC - 1e-9).sum()), calib=dict(c1=c1, ols=list(p_ols), rma=list(p_rma), n=int(len(cal))))
    main_, T3 = run(3.0, nulls=True); res['main_R3'] = main_
    q = T3; sig = q.dlogT > 2 * q.se
    res['aseismic'] = dict(gain_sig_no_event_ge_Mc=sorted(q.index[sig & (q.n_mc == 0)]), n_gain_sig=int(sig.sum()),
                           large_M0_no_gain=sorted(q.index[(q.sumM0 >= np.median(q.sumM0[q.sumM0 > 0])) & ~sig]) if (q.sumM0 > 0).any() else [],
                           decreases=sorted(q.index[q.dT < 0]), n_decreases=int((q.dT < 0).sum()), n_sig_decreases=int((q.dlogT < -2 * q.se).sum()))
    lam = (q.k1 - q.k0) / q.sumM0 ** (2 / 3); LMAX = 1.1e-27
    res['lambda'] = {k: dict(lam=float(lam[k]), rel_lmax=float(lam[k] / LMAX), in_band=bool(1e-3 <= lam[k] / LMAX <= 1e-1))
                     for k in q.index if q.dT[k] > 0 and q.sumM0[k] > 0}
    res['sens'] = {f'R{R}': run(R)[0] for R in (1.5, 5.0)}
    res['sens']['Mc_only_R3'] = run(3.0, mc_only=True)[0]
    for c in ('OLS', 'RMA'): res['sens'][f'cal_{c}_R3'] = run(3.0, cal=c)[0]
    res['groups'] = {g: run(3.0, group=v, nulls=True)[0] for g, v in (('injection', True), ('monitoring', False))}
    m = main_['dT']; o = m['ols']
    res['reading_main'] = ('SUPPORTS MOMENT SCALING' if (np.isfinite(m['rho']) and m['rho'] > 0 and m['p'] < 0.05 and m['null_rot']['diff'] > 0
                                                       and m['null_swap']['diff'] > 0 and (o.get('contains_2_3') or o.get('contains_1')))
                           else 'DOES NOT SUPPORT MOMENT SCALING (as pre-stated)')
    st_ = 'figures_out/fs8_summary'; k = 1
    while os.path.exists(st_ + '.json'): st_ = f'figures_out/fs8_summary_{k}'; k += 1
    json.dump(res, open(st_ + '.json', 'w'), indent=1, default=float); T3.to_csv(st_ + '_rows.csv')
    print(json.dumps({k: v for k, v in res.items() if k != 'choices'}, indent=1, default=float)); print(T3.round(4).to_string()); print('written', st_)


if __name__ == '__main__':
    main()
