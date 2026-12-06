"""Analysis for scenario v9P (log rev 305)."""
import sys, glob, re, pickle, numpy as np, pandas as pd
from scipy.stats import spearmanr
import analyse_v7 as V
OUT = 'out/concept_campaign'
def load(tag): return {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/patch_[0-9]*.pkl')}
def meanD(X, h='HS1'): return pd.Series({s: np.nanmean(V.arr(X, [s], h, 1)[0, V.U]) for s in X})
if sys.argv[1] == 'cal':
    for d in (10, 25, 50, 100):
        X = load(f'_v9Pcal{d}')
        if X: m = meanD(X); print(f'dP {d:3d} um: n {len(m):2d}  median dlogD {m.median():.3f}  IQR {m.quantile(.25):.3f}-{m.quantile(.75):.3f}')
else:
    tags = {'v9': '_v9_test', 'v9P': sys.argv[2], 'CP': sys.argv[3]}; F = V.F; fD = F.dlogD_theis.values; U = V.U
    K = V.K; i58 = [j for j, k in enumerate(K) if U[j] and k[1] == 'inj1p5' or (U[j] and k[0] == 'inj1p5')]; j45 = [j for j, k in enumerate(K) if k == ('inj1p4', 'inj1p5')][0]
    rows = {}
    for nm, tg in tags.items():
        X = load(tg); seeds = sorted(set(X) & set(range(27, 51))); X = {s: X[s] for s in seeds}
        A = V.arr(X, seeds, 'HS1', 1); med = np.nanmedian(A, 0); ok = U & np.isfinite(med) & np.isfinite(fD)
        rho = spearmanr(med[ok], fD[ok])[0]; m = meanD(X)
        conc = np.nanmedian([np.nansum(A[a, i58]) / np.nansum(A[a, U]) for a in range(len(seeds))])
        per = []
        for a in range(len(seeds)):
            q = ok & np.isfinite(A[a]); per.append(spearmanr(A[a, q], fD[q])[0] if q.sum() >= 3 else np.nan)
        rows[nm] = dict(n=len(seeds), mean_dlogD=m.median(), pair_rho=rho, HS8_share=conc, inj1p4_inj1p5=np.nanmedian(A[:, j45]), per_real_rho=np.nanmedian(per), _per=per, _seeds=seeds)
        path = [np.nanmean(V.arr(X, seeds, h, 1)[:, U], 1) for h in V.ORDER]; rows[nm]['path_median'] = np.round(np.median(np.array(path), 1), 3).tolist()
    R = pd.DataFrame(rows).T; print(R.drop(columns=['_per', '_seeds']).to_string())
    a, b = rows['v9P'], rows['CP']; common = [s for s in a['_seeds'] if s in b['_seeds']]
    pa = dict(zip(a['_seeds'], a['_per'])); pb = dict(zip(b['_seeds'], b['_per'])); print('v9P vs CP per-realisation pair rho: higher', sum(pa[s] > pb[s] + 1e-9 for s in common), 'equal', sum(abs(pa[s] - pb[s]) <= 1e-9 for s in common), 'lower', sum(pa[s] < pb[s] - 1e-9 for s in common), 'of', len(common))
    print('field share of inj1p5 pairs:', round(np.nansum(fD[i58]) / np.nansum(fD[U]), 3), ' field inj1p4-inj1p5', round(fD[j45], 2))
