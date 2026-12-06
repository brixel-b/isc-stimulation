"""Analysis for scenario v10 (log rev 311). Usage: python3 analyse_v10.py"""
import glob, re, pickle, numpy as np, pandas as pd
from scipy.stats import spearmanr
import analyse_v7 as V
OUT = 'out/concept_campaign'; U = V.U; K = V.K; fD = V.F.dlogD_theis.values; fS = V.F.dlogS_theis.values
def load(tag):
    X = {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site{tag}_parts/patch_[0-9]*.pkl')}
    return {s: X[s] for s in sorted(X) if 27 <= s <= 50}
i58 = [j for j, k in enumerate(K) if U[j] and 'inj1p5' in k]; j45 = K.index(('inj1p4', 'inj1p5'))
iclo = [j for j, k in enumerate(K) if U[j] and ('prp1p2' in k or 'inj2p5' in k)]
rows, per = {}, {}
for nm, tg in (('v9', '_v9_test'), ('v10', '_v10'), ('CV', '_v10ctrl')):
    X = load(tg); seeds = list(X)
    if not seeds: continue
    A = V.arr(X, seeds, 'HS1', 1); AS = V.arr(X, seeds, 'HS1', 2); med = np.nanmedian(A, 0); ok = U & np.isfinite(med) & np.isfinite(fD)
    pr = []
    for a in range(len(seeds)):
        q = ok & np.isfinite(A[a]); pr.append(spearmanr(A[a, q], fD[q])[0] if q.sum() >= 3 else np.nan)
    per[nm] = dict(zip(seeds, pr))
    clo = {K[j]: (round(float(np.nanmedian(A[:, j])), 2) if np.isfinite(A[:, j]).any() else None, round(float(fD[j]), 2)) for j in iclo}
    path = [round(float(np.nanmedian(np.nanmean(V.arr(X, seeds, h, 1)[:, U], 1))), 3) for h in V.ORDER]
    rows[nm] = dict(n=len(seeds), pair_rho=spearmanr(med[ok], fD[ok])[0], n_pairs=int(ok.sum()), mean_dlogD=np.nanmedian(np.nanmean(A[:, U], 1)),
                    HS8_share=np.nanmedian([np.nansum(A[a, i58]) / np.nansum(A[a, U]) for a in range(len(seeds))]), inj1p4_inj1p5=np.nanmedian(A[:, j45]),
                    mean_dlogS=np.nanmedian(np.nanmean(AS[:, U], 1)), per_real_rho=np.nanmedian(pr), path=path, closed_end_pairs=clo)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 200)
R = pd.DataFrame(rows).T; print(R.drop(columns=['path', 'closed_end_pairs']).to_string()); print(R[['path']].to_string()); print(R[['closed_end_pairs']].to_string())
print('field: mean dlogD', round(np.nanmean(fD[U]), 3), ' mean dlogS', round(np.nanmean(fS[U]), 3), ' inj1p5 share', round(np.nansum(fD[i58]) / np.nansum(fD[U]), 3))
if 'v10' in per and 'CV' in per:
    c = [s for s in per['v10'] if s in per['CV']]; a, b = per['v10'], per['CV']
    print('v10 vs CV per-realisation rho: higher', sum(a[s] > b[s] + 1e-9 for s in c), 'equal', sum(abs(a[s] - b[s]) <= 1e-9 for s in c), 'lower', sum(a[s] < b[s] - 1e-9 for s in c), 'of', len(c))
