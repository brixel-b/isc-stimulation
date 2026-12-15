"""Boundary arrival time pre vs post (pre-registration boundary_prereg.md, tag boundary-prereg-20261215). Field data only."""
import os, sys, json, pickle, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(H, '..', '..')); ROOT = os.path.abspath(os.path.join(EX, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'dfnhm')); from dfnhm import derivfit as DF
OUT = os.path.join(EX, 'out', 'field_boundary'); os.makedirs(OUT, exist_ok=True); FP, FS = os.path.join(OUT, 'pairs.csv'), os.path.join(OUT, 'summary.json')
assert not os.path.exists(FP) and not os.path.exists(FS)
F = pd.read_csv(os.path.join(ROOT, 'data', 'cri_paired_D_v12.csv')); diag = pickle.load(open(os.path.join(ROOT, 'data', 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
DROP, DEV, NCONS = np.log10(1 / 0.7), 0.1, 3
def tb_primary(td, d, ts):
    k = (td >= ts) & (d > 0); t, x = td[k], np.log10(d[k])
    if len(t) < 3: return np.nan, False
    i = int(np.argmax(x))
    return (float(t[i]), True) if (i < len(x) - 1 and np.min(x[i + 1:]) <= x[i] - DROP) else (float(t[-1]), False)
def tb_secondary(td, d, te_c, C, tc):
    k = (td > te_c) & (d > 0); t, x = td[k], np.log10(d[k]); dev = x - np.log10(C * np.exp(-tc / t))
    below = dev < -DEV
    for i in range(len(t) - NCONS + 1):
        if below[i:i + NCONS].all(): return float(t[i]), True
    return (float(td[-1]), False)
rows = []
for x in F.itertuples():
    if x.source not in ('inj2p4', 'inj1p1', 'inj1p4'): continue
    k = f'{x.source}-{x.obs}'
    if (k, 'pre') not in diag or (k, 'post') not in diag: continue
    row = dict(pair=f'{x.source}>{x.obs}', source=x.source, usable=bool(x.usable), group='primary' if x.source == 'inj2p4' else x.source)
    ts_c, te_c = max(x.ts_pre, x.ts_post), min(x.te_pre, x.te_post)
    for c, ts, Q in (('pre', x.ts_pre, x.Qpre), ('post', x.ts_post, x.Qpost)):
        g = diag[(k, c)]; td, d = np.asarray(g['td'], float), np.asarray(g['d'], float)
        t1, ok1 = tb_primary(td, d, ts); row[f'tb1_{c}'], row[f'ok1_{c}'] = t1, ok1
        f = DF.fit_curve(np.asarray(g['tb'], float), np.asarray(g['pb'], float), ts_c, te_c, x.r, False, Q) if te_c > ts_c else None
        t2, ok2 = tb_secondary(td, d, te_c, f['C_kPa'], f['tc']) if f else (np.nan, False); row[f'tb2_{c}'], row[f'ok2_{c}'] = t2, ok2
    for j in ('1', '2'):
        a, b = row[f'ok{j}_pre'], row[f'ok{j}_post']
        row[f'dlogtb{j}'] = np.log10(row[f'tb{j}_pre'] / row[f'tb{j}_post']) if (a and b) else np.nan
        row[f'cens{j}'] = 'both' if (not a and not b) else ('post_only' if a and not b else ('pre_only' if b and not a else ''))
    rows.append(row)
R = pd.DataFrame(rows); R.to_csv(FP, index=False)
def summ(S, j):
    v = S[f'dlogtb{j}'].dropna().values; n = len(v)
    out = dict(n_both=n, median=float(np.median(v)) if n else None, frac_pos=float(np.mean(v > 0)) if n else None,
               censored_post_only=int((S[f'cens{j}'] == 'post_only').sum()), censored_pre_only=int((S[f'cens{j}'] == 'pre_only').sum()), censored_both=int((S[f'cens{j}'] == 'both').sum()))
    if n >= 6:
        out['verdict'] = 'SUPPORTED' if (out['median'] >= 0.15 and out['frac_pos'] >= 0.7) else ('NOT SUPPORTED' if (out['median'] <= 0 or out['frac_pos'] < 0.5) else 'WEAK')
    else: out['verdict'] = 'DESCRIPTIVE ONLY (< 6 pairs)'
    return out
P = R[(R.group == 'primary') & R.usable]
S = dict(primary=summ(P, '1'), primary_secondary_rule=summ(P, '2'), inj2p4_all_pairs=summ(R[R.group == 'primary'], '1'),
         inj1p1=summ(R[R.group == 'inj1p1'], '1'), inj1p4=summ(R[R.group == 'inj1p4'], '1'), theis_common_median=0.3225, note='verdict only on primary (primary rule)')
json.dump(S, open(FS, 'x'), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
print(R[['pair', 'usable', 'tb1_pre', 'tb1_post', 'ok1_pre', 'ok1_post', 'dlogtb1', 'dlogtb2']].round(3).to_string())
