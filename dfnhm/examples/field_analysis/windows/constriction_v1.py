"""Check A (24 Dec 2026, descriptive; defined in the running log before running): pair bottleneck log T* (maximin path through rock,
borehole segments are conduits and not counted as the minimum, as bottleneck_location_v10) in pre and K5, vs the ON onset change K5 - K0. usage: python3 field_analysis/windows/constriction_v1.py <dir> <model> <out.json>"""
import os, sys, json, glob, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
O = pd.read_csv(os.path.join(EX, 'out', 'onset', 'pairs.csv')); BOTH = {f'{s}|{o}' for s, o, d in zip(O.source, O.obs, O.dlog_ton) if np.isfinite(d)}
from scipy.stats import spearmanr
D, MODEL, OUTF = sys.argv[1:4]; assert not os.path.exists(OUTF)
def bottleneck(si, sj, w, ok, pairs, nn):
    o = np.argsort(-w); par = np.arange(nn); res = {}; todo = {i: p for i, p in enumerate(pairs)}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in o:
        if not ok[e]: continue
        a, b = f(si[e]), f(sj[e])
        if a == b: continue
        par[a] = b
        for i in [i for i, (u, v) in todo.items() if f(u) == f(v)]: res[i] = float(w[e]); del todo[i]
        if not todo: break
    return [res.get(i, np.nan) for i in range(len(pairs))]
out = {}
for fz in sorted(glob.glob(os.path.join(D, MODEL, 'seg_*.npz'))):
    sd = fz.split('_')[-1][:-4]; Z = np.load(fz); R = json.load(open(os.path.join(D, MODEL, f'r{sd}.json')))
    si, sj = Z['seg_i'], Z['seg_j']; bh = Z['bh'].astype(bool); ok = np.ones(len(si), bool); nn = int(max(si.max(), sj.max())) + 1; P = [tuple(x) for x in Z['pair_nodes']]
    lt = lambda b: np.where(bh, np.inf, np.log10(float(Z['rho_g']) * b ** 3 / (12 * float(Z['mu']))))
    tp, t5 = np.array(bottleneck(si, sj, lt(Z['b_pre']), ok, P, nn)), np.array(bottleneck(si, sj, lt(Z['b_K5']), ok, P, nn))
    tp[~np.isfinite(tp)] = np.nan; t5[~np.isfinite(t5)] = np.nan; dT = t5 - tp; keys = list(Z['pairs']); st = R['states']
    def ton(k, p):
        for kk, v in st[k].items():
            if kk == p.replace('|', '>'): return v.get('ton_on')
        return None
    don = []
    for p in keys:
        a, b = ton('K0', p), ton('K5', p); don.append(np.log10(a / b) if a and b and a > 0 and b > 0 and not (a <= 20 and b <= 20) else np.nan)   # + = earlier in K5
    don = np.array(don); m = np.isfinite(dT) & np.isfinite(don)
    rho = spearmanr(dT[m], don[m])[0] if m.sum() > 4 else None
    out[sd] = dict(n_pairs=len(keys), n_both=int(m.sum()), share_Tstar_up_0p1=float(np.mean(dT[np.isfinite(dT)] > 0.1)), median_dlogTstar=float(np.nanmedian(dT)),
                   median_dlogTstar_opened=float(np.nanmedian(dT[dT > 0.1])) if np.any(dT > 0.1) else None, median_onset_change=float(np.nanmedian(don[m])),
                   median_onset_change_Tstar_up=float(np.nanmedian(don[m & (dT > 0.1)])) if np.any(m & (dT > 0.1)) else None,
                   median_onset_change_Tstar_flat=float(np.nanmedian(don[m & (dT <= 0.1)])) if np.any(m & (dT <= 0.1)) else None, spearman=rho)
    fb = np.array([p in BOTH for p in keys]) & m
    out[sd].update(field_both=dict(n=int(fb.sum()), median_onset_change=float(np.median(don[fb])), share_Tstar_up_0p1=float(np.mean(dT[fb] > 0.1)),
                   onset_change_Tstar_up=float(np.median(don[fb & (dT > 0.1)])) if np.any(fb & (dT > 0.1)) else None,
                   onset_change_Tstar_flat=float(np.median(don[fb & (dT <= 0.1)])) if np.any(fb & (dT <= 0.1)) else None, spearman=float(spearmanr(dT[fb], don[fb])[0])))
    print(sd, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in out[sd].items()})
json.dump(out, open(OUTF, 'x'), indent=1)
