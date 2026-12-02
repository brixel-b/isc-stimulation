"""PROTOCOL v7 copy of analyse_v4.py: field values from link table v12 (Theis, protocol v1.3; usable links only, others NaN),
model link values from FIT_PROTO=v13 runs. Adds dlogD means restricted to the field-usable links. Usage: python analyse_v7.py [TAG ...]"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import sys, glob, re, json, pickle, os, numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
OUT = 'out/concept_campaign'
VARIANTS = {'_v7_main': 'v7 main (line, 1e5/1e4, 5 m)', '_v7_s2': 'v7 point 1e4/1e4, 10 m', '_v7_s3': 'v7 point 1e5/1e3, 5 m', '_v7_s4': 'v7 point 1e4/1e4, 5 m', '_v7_s5': 'v7 line 1e5/1e5, 5 m', '_v7_s6': 'v7 line 1e5/1e4, 10 m', '_v7_v6set': 'v7 fits, v6 setting (line 1e5/1e3, 10 m)',
            '_v7_L120': 'v7 domain 120 m', '_v7_d61': 'v7 delta 61 um', '_v7_d110': 'v7 delta 110 um', '_v7_ev2': 'v7 event distance 2 m', '_v7_noflow': 'v7 no-flow edge',
            '_v7_match': 'v7 source dp matched', '_v7_A': 'v7 rule A: whole host fracture', '_v7_B': 'v7 rule B: pressure-placed opening (no rotated set)',
            '_v7_sparse': 'v7 sparse network', '_v7_dense': 'v7 dense network', '_v7_long': 'v7 long fractures', '_v7_short': 'v7 short fractures',
            '_v7_semicorr': 'v7 semicorrelated T-length', '_v7_above': 'v7 above-threshold network'}
V4 = {'_v4': 'main (default rule, p0 edge)', '_v4_ev05': 'event distance 0.5 m', '_v4_ev2': 'event distance 2 m', '_v4_d61': 'delta 61 um', '_v4_d110': 'delta 110 um',
            '_v4_fc0': 'closure 0%', '_v4_fc50': 'closure 50%', '_v4_noflow': 'no-flow edge', '_v4_taper25': 'fault taper from 25 m', '_v5': 'v5 main (line, 1e5/1e3, 10 m)', '_v5_a4b4': 'v5 line 1e4/1e4', '_v5_point': 'v5 point 1e4/1e3', '_v6': 'v6 main (segment rules)', '_v6_A': 'v6 rule A: whole host fracture', '_v6_B': 'v6 rule B: pressure-placed opening (no rotated set)', '_v6_L120': 'v6 domain 120 m', '_v6_sparse': 'v6 sparse network', '_v6_dense': 'v6 dense network', '_v6_long': 'v6 long fractures', '_v6_short': 'v6 short fractures', '_v6_d61': 'v6 delta 61 um', '_v6_d110': 'v6 delta 110 um', '_v6_ev2': 'v6 event distance 2 m', '_v6_above': 'v6 above-threshold network', '_v6_semicorr': 'v6 semicorrelated T-length', '_v6_noflow': 'v6 no-flow edge', '_v6_match': 'v6 source dp matched'}
F = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D_v12.csv'); K = list(zip(F.source, F.obs)); U = F.usable.values.astype(bool)
fD, fS, fT = (np.log10(F[a + '1'] / F[a + '0']).values for a in ('D', 'S', 'T'))
MODE = {'_v6_A': 'events_host', '_v6_B': 'pressure', '_v7_A': 'events_host', '_v7_B': 'pressure'}                       # opening rule per ensemble (default: event clouds)
SEEDS = {'_v5': '3-50', '_v6': '3-50', '_v7_main': '3-50'}                                       # expected seeds (default 3-18); checked by site_ensemble_check
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
def load(tag, m):
    return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/{m}_[0-9]*.pkl')}
def arr(R, seeds, h, i):
    A = np.full((len(seeds), len(K)), np.nan)
    for a, s in enumerate(seeds):
        L0, L1 = R[s]['links0'], R[s]['snaps'][h]['links']
        for j, k in enumerate(K):
            if L0[k][0] and L1[k][0] and L0[k][i] > 0 and L1[k][i] > 0: A[a, j] = np.log10(L1[k][i] / L0[k][i])
    return A
def rho(A, f):
    med = np.nanmedian(A, 0); ok = np.isfinite(med) & np.isfinite(f)   # v7: field-usable links only
    return spearmanr(med[ok], f[ok]) if ok.sum() > 3 else (np.nan, np.nan)
def slope(R, s):
    L0, L1 = R[s]['links0'], R[s]['snaps']['HS1']['links']
    d = np.array([(L0[k][1], L1[k][1]) for k in K if L0[k][0] and L1[k][0] and L0[k][1] > 0 and L1[k][1] > 0])
    return np.polyfit(np.log10(d[:, 0]), np.log10(d[:, 1] / d[:, 0]), 1)[0] if len(d) >= 8 else np.nan
def analyse(tag, nboot=2000):
    import site_ensemble_check as SC
    m = MODE.get(tag, 'events'); E, R = load(tag, m), load(tag, m + '_rot'); single = not R
    seeds = sorted(E) if single else sorted(set(E) & set(R)); row = dict(tag=tag, variant=VARIANTS.get(tag, tag), mode=m, n_real=len(E), n_rot=len(R), n_paired=0 if single else len(seeds))
    if len(seeds) < 2: row['status'] = 'too few runs'; return row, None
    fails, s_ = SC.check(f'{OUT}/site{tag}_parts', m, SEEDS.get(tag, '3-18'), verbose=False, single=single)
    row.update(qc_worst=s_['qc_worst'], res_worst=s_['res_worst'], rotation_ok=not any('identical' in f for f in fails), params=json.dumps(E[seeds[0]]['params']),
               status='OK' if not fails else 'FAILED CHECKS: ' + '; '.join(fails))
    rng = np.random.default_rng(0); A = {}
    for nm, X in ((('real', E),) if single else (('real', E), ('rot', R))):
        AD, AS, AT = arr(X, seeds, 'HS1', 1), arr(X, seeds, 'HS1', 2), arr(X, seeds, 'HS1', 3); A[nm] = AD
        r, p = rho(AD, fD)
        row.update({f'{nm}_dlogD_usable': np.nanmean(AD[:, U]), f'{nm}_nlinks': float(np.mean(np.isfinite(AD).sum(1))), f'{nm}_dlogD': np.nanmean(AD), f'{nm}_dlogS': np.nanmean(AS), f'{nm}_dlogT': np.nanmean(AT), f'{nm}_rhoD': r, f'{nm}_pD': p,
                    f'{nm}_rhoS': rho(AS, fS)[0], f'{nm}_slope': np.nanmedian([slope(X, s) for s in seeds]), f'{nm}_resp_pre': np.mean([[X[s]['links0'][k][0] for k in K] for s in seeds])})
        row[f'{nm}_path'] = json.dumps({h: round(float(np.nanmean(arr(X, seeds, h, 1))), 3) for h in ORDER})
    if single: return row, A                                                    # rule B: no rotated set; compare with the main ensemble's null
    obs = rho(A['real'], fD)[0] - rho(A['rot'], fD)[0]; null = []
    for _ in range(nboot):
        sw = rng.random(len(seeds)) < 0.5; null.append(rho(np.where(sw[:, None], A['rot'], A['real']), fD)[0] - rho(np.where(sw[:, None], A['real'], A['rot']), fD)[0])
    x, y = np.nanmean(A['real'], 1), np.nanmean(A['rot'], 1); ok = np.isfinite(x) & np.isfinite(y)
    row.update(delta_rho=obs, swap_p=float(np.mean(np.array(null) >= obs)), real_larger=int(np.sum(x[ok] > y[ok])), mag_p=float(wilcoxon(x[ok], y[ok])[1]) if ok.sum() > 5 else np.nan)
    return row, A
if __name__ == '__main__':
    tags = sys.argv[1:] or list(VARIANTS)
    rows = []
    for t in tags:
        r, _ = analyse(t); rows.append(r); print({k: ((f'{v:.1e}' if k == 'qc_worst' else round(v, 3)) if isinstance(v, (float, np.floating)) else v) for k, v in r.items() if not k.endswith('_path') and k != 'params'}, flush=True)
    df = pd.DataFrame(rows); df.insert(2, 'field_dlogD', np.nanmean(fD)); df.to_csv(os.environ.get('TABLE', f'{OUT}/v7_results_table.csv'), index=False)
    cols = ['variant', 'status', 'n_paired', 'qc_worst', 'real_nlinks', 'real_dlogD_usable', 'rot_dlogD_usable', 'real_dlogD', 'rot_dlogD', 'real_dlogS', 'real_dlogT', 'real_rhoD', 'rot_rhoD', 'swap_p', 'real_larger', 'real_slope', 'rot_slope']
    show = df[[c for c in cols if c in df]].copy(); show['qc_worst'] = show['qc_worst'].map(lambda v: f'{v:.1e}')
    print(show.round(3).to_string(index=False))
