"""Ensemble E1 summary (procedure in ensemble_e1_prereg.md, written before the run). usage (from dfnhm/examples): python3 field_analysis/windows/ensemble_e1_summary.py <out dir, e.g. out/scen_e1_v24> -> <dir>/summary_e1.json"""
import os, sys, json, glob, subprocess, numpy as np, pandas as pd
from scipy.stats import beta
D = sys.argv[1]; EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')); OUTF = os.path.join(D, 'summary_e1.json'); assert not os.path.exists(OUTF)
SIGF = os.path.join(D, 'v16u8_signatures_v3.json')
R = {int(os.path.basename(f)[1:-5]): json.load(open(f)) for f in glob.glob(os.path.join(D, 'v16u8', 'r*.json'))}
passing = sorted(s for s, r in R.items() if r.get('passes', True))
PD = os.path.join(D, 'passing'); SIGF = os.path.join(PD, 'v16u8_signatures_v3.json')   # scen_sig_v3 reads every r*.json: run it on the passing records only
if not os.path.exists(SIGF):
    os.makedirs(os.path.join(PD, 'v16u8'), exist_ok=True)
    for sd in passing:
        dst = os.path.join(PD, 'v16u8', f'r{sd}.json')
        if not os.path.exists(dst): os.symlink(os.path.abspath(os.path.join(D, 'v16u8', f'r{sd}.json')), dst)
    subprocess.run([sys.executable, os.path.join(EX, 'field_analysis', 'windows', 'scen_sig_v3.py'), PD, 'v16u8'], check=True, cwd=EX)
SG = json.load(open(SIGF))
O = pd.read_csv(os.path.join(EX, 'out', 'onset', 'pairs.csv')); O = O[np.isfinite(O.dlog_ton)]; FO = {f'{a}>{b}': d for a, b, d in zip(O.source, O.obs, O.dlog_ton)}
rows, pp = [], []
for sd in passing:
    r = R[sd]; pre, st = r['states']['pre'], r['states']['K9o']; g = SG[str(sd)]['K9o']; v = lambda x: np.nan if x is None else x
    c = [p for p in pre if 'logT' in pre[p] and 'logT' in st.get(p, {})]
    t = np.array([st[p]['logT'] - pre[p]['logT'] for p in c]); s = np.array([st[p]['logS'] - pre[p]['logS'] for p in c])
    on = {}
    for p in FO:
        a_, b_ = pre.get(p, {}).get('ton_on'), st.get(p, {}).get('ton_on')
        if a_ and b_ and np.isfinite(a_) and np.isfinite(b_) and a_ > 0 and b_ > 0 and not (a_ <= 20 and b_ <= 20): on[p] = np.log10(a_ / b_)
    rows.append(dict(seed=sd, s1=v(g['s1']), s2=v(g['s2']), s4=v(g['s4']), dT=np.median(t) if len(t) else np.nan, dS=np.median(s) if len(s) else np.nan, dD=np.median(t - s) if len(t) else np.nan,
                     dDapp=np.median(list(on.values())) if on else np.nan, n_theis=len(c), n_onset=len(on), bridge_len=r['seal'].get('k9_length'),
                     bridges={h: (x.get('target'), round(x.get('sealed_len', 0), 1)) for h, x in r['seal'].get('k9', {}).items() if x.get('target')}))
    pp += [dict(seed=sd, pair=p, src=p.split('>')[0], kind='theis', dT=st[p]['logT'] - pre[p]['logT'], dS=st[p]['logS'] - pre[p]['logS']) for p in c] + [dict(seed=sd, pair=p, src=p.split('>')[0], kind='onset', on=v_) for p, v_ in on.items()]
T = pd.DataFrame(rows); T['field_like'] = (T.s1 > 0.02) & (T.dS < -0.02); n, k = len(T), int(T.field_like.sum())
ci = [float(beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0, float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0]
PP = pd.DataFrame(pp); FL = T.seed[T.field_like].tolist(); rng = np.random.default_rng(20261225)
def pooled(sub, col, fn=np.median, nb=2000):
    if sub.empty: return None
    seeds = sub.seed.unique(); est = float(fn(sub[col])); m = []
    for _ in range(nb):
        parts = []
        for sd in rng.choice(seeds, len(seeds)):
            q = sub[sub.seed == sd]; srcs = q.src.unique(); parts += [q[q.src == u] for u in rng.choice(srcs, len(srcs))]
        m.append(fn(pd.concat(parts)[col]))
    return dict(median=est, ci=[float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))], n_pairs=int(len(sub)), n_networks=int(len(seeds)))
pool = {}
if FL:
    th = PP[(PP.kind == 'theis') & PP.seed.isin(FL)].copy(); th['dD'] = th.dT - th.dS; onp = PP[(PP.kind == 'onset') & PP.seed.isin(FL)]
    pool = dict(dT=pooled(th, 'dT'), dS=pooled(th, 'dS'), dD=pooled(th, 'dD'), dDapp=pooled(onp, 'on'))
out = dict(n_screened=len(R), n_passing=n, field_like=k, share=k / n if n else None, share_ci95=ci, field_like_seeds=FL,
           s1_pos=int((T.s1 > 0.02).sum()), dS_neg=int((T.dS < -0.02).sum()),
           medians={c_: float(np.nanmedian(T[c_])) for c_ in ('s1', 's2', 's4', 'dT', 'dS', 'dD', 'dDapp')}, pooled_field_like=pool,
           networks=T.drop(columns=['bridges']).to_dict('records'), bridges={int(r_['seed']): r_['bridges'] for r_ in rows if r_['seed'] in FL})
json.dump(out, open(OUTF, 'x'), indent=1, default=float)
print('screened', len(R), 'passing', n, 'field-like', k, 'share %.3f CI [%.3f, %.3f]' % (out['share'] or 0, *ci)); print('medians', {a: round(b, 3) for a, b in out['medians'].items()}); print('pooled', json.dumps(pool, default=float)[:600])
