"""LIN1: rate-linearity check for INJ1.P1 (pre-registered 11 Dec 2026, Docs log; rules committed before any result).
Question: post-stimulation INJ1.P1 was tested at 200 mL/min (pre: 50). Is the cross-hole response linear in rate, so that
Q-normalisation (as used in INV1/Theis) is valid for the INJ1.P1 pairs?
Data: the three analysable post tests at INJ1.P1 on raw records (no corrections), rates from common_q:
   c = SW_CRI_INJ11_3, 33.33 mL/min (9 Mar);  a = SW_CRI_INJ11_1, 100 mL/min (7 Mar);  d = FS_CRI_INJ11_1, 200 mL/min (10 Mar).
Curves: dp(t) - dp(0) for the source (inj1p1) and the 8 observers of INJ1.P1 in the 36-pair set
   (inj2p3, inj2p4, inj1p3, prp1p3, prp1p1, prp1p2, inj1p4, inj2p5).
Metric: in 20/decade log bins from t = 30 s to the end of the shorter test of each comparison, the median over bins of
   D = log10(dp/Q)_d - log10(dp/Q)_x, x in {c, a}. An observer enters only if its dp at the end of the common window
   is >= 1 kPa in BOTH tests compared (noise floor). Source reported separately (skin and near-well effects).
Primary: median over eligible observers of D(d vs c), the widest rate ratio (6x).
Reading: |D| <= 0.10 -> LINEAR (Q-normalisation valid; no flag on INJ1.P1 pairs);
         D <= -0.15 -> NONLINEAR, normalised response lower at the higher rate (pressure-dependent opening): flag the INJ1.P1 pairs;
         D >= +0.15 -> NONLINEAR in the other direction (e.g. residual pressure / boundary): flag and report;
         otherwise AMBIGUOUS.
Secondary (descriptive): D(d vs a); Bourdet derivative curves; source dp at 200 mL/min against the HS2 effective normal stress (4.6 MPa).
Caveats fixed in advance: tests on different days with preceding tests (start pressures 78-80 kPa); the check tests the POST state,
   which is the side tested at the higher rate. It cannot test the pre state at 200 mL/min.
  python lin1_inj1p1.py -> figures_out/lin1_summary.json, lin1_fig[_k].png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RAW = '/home/claude/rawcri/post/postCri/01_raw files/inj1p1'
OUT = os.path.join(HERE, 'figures_out')
Q = {'c': 33.33, 'a': 100.0, 'd': 200.0}
OBS = ['inj2p3', 'inj2p4', 'inj1p3', 'prp1p3', 'prp1p1', 'prp1p2', 'inj1p4', 'inj2p5']
T0, NB, FLOOR = 30.0, 20, 1.0
def col(o): return o[:-2] + '_' + o[-2:]
def load(run):
    D = {}
    for kind in ('inj', 'mon'):
        d = pd.read_csv(f'{RAW}/cri_inj1p1_{kind}_{run}_bu.txt', sep='\t'); t = d['e_time'].values.astype(float)
        for c in d.columns[1:]: D[c] = (t, d[c].values.astype(float) - d[c].values[0])
    return D
def binned(t, p, t1):
    e = 10 ** np.arange(np.log10(T0), np.log10(t1) + 1e-9, 1 / NB); m = []
    for lo, hi in zip(e[:-1], e[1:]):
        k = (t >= lo) & (t < hi); m.append(np.median(p[k]) if k.any() else np.nan)
    return np.sqrt(e[:-1] * e[1:]), np.array(m)
def tend(run):
    # injection end = time of max source pressure (shut-in follows); conservative: use the source record
    t, p = load(run)['inj1_p1']; return float(t[np.nanargmax(p)])
def compare(x, y='d'):
    A, B = load(y), load(x); t1 = min(tend(x), tend(y)); res = {}
    for o in ['inj1p1'] + OBS:
        if col(o) not in A or col(o) not in B: res[o] = dict(eligible=False, why='missing'); continue
        tb, pa = binned(*A[col(o)], t1); _, pb = binned(*B[col(o)], t1)
        end_a, end_b = np.nanmedian(pa[-3:]), np.nanmedian(pb[-3:])
        ok = end_a >= FLOOR and end_b >= FLOOR
        with np.errstate(invalid='ignore', divide='ignore'):
            dd = np.log10(pa / Q[y]) - np.log10(pb / Q[x])
        k = np.isfinite(dd) & (pa > 0.3) & (pb > 0.3)
        res[o] = dict(eligible=bool(ok) if o != 'inj1p1' else None, end_dp_kPa=[float(end_a), float(end_b)],
                      D_median=float(np.median(dd[k])) if k.any() else None, n_bins=int(k.sum()), t1_s=t1)
    obs = [v['D_median'] for o, v in res.items() if o != 'inj1p1' and v.get('eligible') and v['D_median'] is not None]
    return res, (float(np.median(obs)) if obs else None), len(obs)
def reading(D):
    if D is None: return 'NOT DETERMINABLE'
    if abs(D) <= 0.10: return 'LINEAR'
    if D <= -0.15: return 'NONLINEAR (lower normalised response at higher rate)'
    if D >= 0.15: return 'NONLINEAR (higher normalised response at higher rate)'
    return 'AMBIGUOUS'
if __name__ == '__main__':
    if os.environ.get('CHECKS_ONLY'):
        for r in 'cad': print(r, tend(r), sorted(load(r))[:3])
        sys.exit()
    fn = os.path.join(OUT, 'lin1_summary.json'); assert not os.path.exists(fn)
    rc, Dc, nc = compare('c'); ra, Da, na = compare('a')
    S = dict(primary=dict(comparison='d (200) vs c (33.33)', D=Dc, n_obs=nc, reading=reading(Dc), per_interval=rc),
             secondary=dict(comparison='d (200) vs a (100)', D=Da, n_obs=na, reading=reading(Da), per_interval=ra),
             source_dp_200_kPa=rc['inj1p1']['end_dp_kPa'][0], sigma_n_eff_HS2_MPa=4.6)
    json.dump(S, open(fn, 'w'), indent=1); print(json.dumps({k: (v if k.startswith('s') else {kk: vv for kk, vv in v.items() if kk != 'per_interval'}) for k, v in S.items()}, indent=1))
